"""Step 5: download the departure-index rasters (tiled, no Drive), rasterise FAO-UNOSAT cropland damage on the
same grid, and compare. Everything caches under outputs/damage/ (delete a file to recompute it).
Run:  python 05_compare_unosat.py
"""
import importlib
import io
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import geopandas as gpd
import pyogrio
import rasterio
from rasterio import features
from rasterio.transform import Affine
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from common import ee, GAZA_GEOM

base = importlib.import_module("03_damage_baseline")
WINDOWS, FIT_END, MIN_OBS = base.WINDOWS, base.FIT_END, base.MIN_OBS

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs", "damage")
RAS = os.path.join(OUT, "rasters")
TILES = os.path.join(RAS, "tiles")
os.makedirs(TILES, exist_ok=True)
GDB = os.path.join(HERE, "data", "unosat_cropland", "FAO-PAL-015_UNOSAT_Cropland_DA_GDB_July2025",
                   "UNOSAT_GazaStrip_Agriculture_DA_GDB_v2.gdb")
GOV = os.path.join(HERE, "data", "boundaries", "gaza_governorates.gpkg")
THR = __import__("json").load(open(os.path.join(OUT, "holdout_summary.json")))["threshold"]
NODATA = -32768

# grid: 10 m, EPSG:32636, origin on a 10 m multiple, covers the governorate bounds (615.96-648.85 E, 3454.67-3496.50 N) + margin
X0, Y0, W, H, TS = 615800.0, 3496800.0, 3350, 4350, 400
TR = Affine(10, 0, X0, 0, -10, Y0)


# ---------------------------------------------------------------- 1. tiled download
def fetch(img, c0, r0, w, h, tries=2):
    """computePixels for a pixel box of the grid; on repeated failure split into 4 and retry smaller."""
    grid = {"dimensions": {"width": w, "height": h},
            "affineTransform": {"scaleX": 10, "shearX": 0, "translateX": X0 + 10 * c0,
                                "shearY": 0, "scaleY": -10, "translateY": Y0 - 10 * r0},
            "crsCode": "EPSG:32636"}
    for k in range(tries):
        try:
            raw = ee.data.computePixels({"expression": img, "fileFormat": "GEO_TIFF", "grid": grid})
            with rasterio.MemoryFile(raw) as mf, mf.open() as src:
                return src.read()
        except Exception as e:  # noqa: BLE001
            print(f"    retry {k + 1} box c{c0} r{r0} {w}x{h}: {str(e)[:120]}", flush=True)
            time.sleep(5 * (k + 1))
    if min(w, h) < 200:
        raise RuntimeError(f"box c{c0} r{r0} {w}x{h} failed")
    hw, hh = w // 2, h // 2
    out = None
    parts = [(0, 0, hw, hh), (hw, 0, w - hw, hh), (0, hh, hw, h - hh), (hw, hh, w - hw, h - hh)]
    for dc, dr, ww, hh2 in parts:
        a = fetch(img, c0 + dc, r0 + dr, ww, hh2, tries)
        if out is None:
            out = np.full((a.shape[0], h, w), NODATA, dtype=a.dtype)
        out[:, dr:dr + hh2, dc:dc + ww] = a
    return out


def tile_boxes():
    """Tile boxes that touch the Strip (governorates buffered 500 m)."""
    gov = gpd.read_file(GOV).to_crs(32636)
    geom = gov.union_all().buffer(500)
    from shapely.geometry import box
    boxes = []
    for r in range(0, H, TS):
        for c in range(0, W, TS):
            w, h = min(TS, W - c), min(TS, H - r)
            if geom.intersects(box(X0 + 10 * c, Y0 - 10 * (r + h), X0 + 10 * (c + w), Y0 - 10 * r)):
                boxes.append((c, r, w, h))
    return boxes


def region_geom(c, r, w, h):
    return ee.Geometry.Rectangle([X0 + 10 * c, Y0 - 10 * (r + h), X0 + 10 * (c + w), Y0 - 10 * r],
                                 proj="EPSG:32636", geodesic=False)


def window_image(win, span, region):
    z = base.zscores_ee(region, FIT_END, {win: span})
    zi = z.select(f"z_{win}").multiply(100).round().clamp(-32767, 32767).rename("z")
    ni = z.select(f"n_{win}").rename("n")
    di = z.select(f"d_{win}").multiply(1e4).round().clamp(-32767, 32767).rename("d")
    return ee.Image.cat([zi, ni, di]).toInt16().unmask(NODATA)


def mosaic(name, boxes, make_img, dtype, nb, band_names, nodata):
    path = os.path.join(RAS, f"{name}.tif")
    if os.path.exists(path):
        return path
    os.makedirs(os.path.join(TILES, name), exist_ok=True)

    def one(b):
        c, r, w, h = b
        tp = os.path.join(TILES, name, f"c{c}_r{r}.npy")
        if os.path.exists(tp):
            return b, np.load(tp)
        t0 = time.time()
        a = fetch(make_img(region_geom(*b)), c, r, w, h)
        np.save(tp, a)
        print(f"  {name} tile c{c} r{r} {w}x{h} done in {time.time() - t0:.0f}s", flush=True)
        return b, a

    full = np.full((nb, H, W), nodata, dtype=dtype)
    with ThreadPoolExecutor(1) as ex:  # ponytail: ee client hung with threads; parallelism = one process per window (argv)
        for (c, r, w, h), a in ex.map(one, boxes):
            full[:, r:r + h, c:c + w] = a
    with rasterio.open(path, "w", driver="GTiff", height=H, width=W, count=nb, dtype=dtype, crs="EPSG:32636",
                       transform=TR, nodata=nodata, compress="deflate", tiled=True) as dst:
        dst.write(full)
        for i, n in enumerate(band_names, 1):
            dst.set_band_description(i, n)
    return path


def download_all():
    boxes = tile_boxes()
    print(f"{len(boxes)} tiles of up to {TS}x{TS} px per raster (grid {W}x{H})", flush=True)
    t0 = time.time()
    paths = {}
    only = [a for a in sys.argv[1:] if a in WINDOWS or a == "wc"]
    for win, span in WINDOWS.items():
        if only and win not in only:
            paths[win] = os.path.join(RAS, f"index_{win}.tif")
            continue
        paths[win] = mosaic(f"index_{win}", boxes, lambda reg, win=win, span=span: window_image(win, span, reg),
                            "int16", 3, ["z_x100", "n", "d_x1e4"], NODATA)
        print(f"{win} done, elapsed {time.time() - t0:.0f}s", flush=True)
    wc = lambda reg: base.cropland_mask().unmask(0).toUint8()  # noqa: E731
    if not only or "wc" in only:
        mosaic("worldcover_crop_tree", boxes, wc, "uint8", 1, ["mask"], 255)
    if only:
        raise SystemExit("download-only run finished")
    print(f"all rasters done, elapsed {time.time() - t0:.0f}s", flush=True)
    return paths


# ---------------------------------------------------------------- 2. vectors on the grid
def read_layer(name):
    g = gpd.read_file(GDB, layer=name).to_crs(32636)
    g["geometry"] = g.geometry.force_2d()
    return g


def layer_table():
    rows = []
    for n, _ in pyogrio.list_layers(GDB):
        m = re.search(r"_(\d{8})$", n)
        if n.startswith("Cropland_Damage") and m:
            rows.append((pd.Timestamp(m.group(1)), n))
    return pd.DataFrame(sorted(rows), columns=["date", "layer"])


def match_layers():
    lt = layer_table()
    rows = []
    for win, (a, b) in WINDOWS.items():
        end = pd.Timestamp(b) - pd.Timedelta(days=1)  # window end is exclusive
        i = (lt.date - end).abs().idxmin()
        rows.append({"window": win, "window_end": end.date(), "layer": lt.layer[i], "layer_date": lt.date[i].date(),
                     "gap_days": int((lt.date[i] - end).days)})
    return lt, pd.DataFrame(rows)


def rast(geoms, shape=(H, W)):
    return features.rasterize([(g, 1) for g in geoms if g is not None and not g.is_empty], out_shape=shape,
                              transform=TR, fill=0, dtype="uint8")


# ---------------------------------------------------------------- 3. analysis
def main():
    paths = download_all()
    lt, match = match_layers()
    print(lt.to_string(), "\n", match.to_string(), flush=True)
    match.to_csv(os.path.join(OUT, "compare_unosat_layer_matching.csv"), index=False)

    gov = gpd.read_file(GOV).to_crs(32636)
    gid = features.rasterize([(g, i + 1) for i, g in enumerate(gov.geometry)], out_shape=(H, W), transform=TR,
                             fill=0, dtype="uint8")
    names = gov.adm2_name.tolist()
    gids = [0] + list(range(1, len(names) + 1))

    rows, cell_rows, strip_rows = [], [], []
    cats_by_win, fp_info = {}, []
    for _, m in match.iterrows():
        win = m.window
        with rasterio.open(paths[win]) as s:
            z, n, d = s.read()
        zf = np.where(z == NODATA, np.nan, z / 100.0)
        obs_all = (n != NODATA) & (n >= MIN_OBS) & (z != NODATA)
        lay = read_layer(m.layer)
        dam_v = lay[lay.Class == "Damaged cropland"]
        # ponytail: no shapely union (3M vertices, hours); rasterise both classes, classes are disjoint dissolved features
        fp = rast(lay.geometry).astype(bool)
        dam = rast(dam_v.geometry).astype(bool) & fp
        obs = fp & obs_all
        fp_info.append((win, fp.sum() / 100, obs.sum() / 100, (fp & (gid == 0)).sum() / 100))
        ha = 0.01  # 10 m pixel = 0.01 ha (EPSG:32636 map area)

        # per-governorate and Strip tables on the footprint
        for gi, gname in zip(gids + ["Strip"], ["(outside governorates)"] + names + ["Strip (all footprint)"]):
            sel = np.ones((H, W), bool) if gi == "Strip" else (gid == gi)
            o = obs & sel
            r = {"window": win, "governorate": gname, "footprint_ha_raster": (fp & sel).sum() * ha,
                 "observed_ha": o.sum() * ha}
            for lab, t in [("thr", THR), ("m2", -2.0)]:
                b = o.sum() and (o & (zf < t)).sum() * ha
                r[f"idx_ha_z<{t:.2f}"] = b
                r[f"idx_pct_z<{t:.2f}"] = 100 * b / (o.sum() * ha) if o.sum() else np.nan
            r["fao_layer"], r["fao_date"] = m.layer_date, str(m.layer_date)
            vf, vd = (fp & sel).sum() * ha, (dam & sel).sum() * ha  # FAO ha rasterised on the same 10 m grid
            if gi == "Strip":  # exact vector areas (EPSG:32636), no overlay
                vf, vd = lay.geometry.area.sum() / 1e4, dam_v.geometry.area.sum() / 1e4
            r["fao_footprint_ha"], r["fao_damaged_ha"] = vf, vd
            r["fao_damaged_pct"] = 100 * vd / vf if vf else np.nan
            rows.append(r)

        # pixel-level agreement inside the footprint (observed pixels)
        for lab, t in [("thr", THR), ("m2", -2.0)]:
            idx = obs & (zf < t)
            fa = dam & obs
            both, only_f, only_i = (fa & idx).sum(), (fa & ~idx).sum(), (~fa & idx & obs).sum()
            nei = (obs & ~fa & ~idx).sum()
            tot = both + only_f + only_i + nei
            cell_rows.append({"window": win, "threshold": round(t, 2), "fao_layer": m.layer_date,
                              "ha_both_damaged": both * ha, "ha_only_FAO_UNOSAT": only_f * ha,
                              "ha_only_this_index": only_i * ha, "ha_neither": nei * ha, "ha_total": tot * ha,
                              "overall_agreement_pct": 100 * (both + nei) / tot,
                              "pct_of_FAO_damaged_flagged_by_index": 100 * both / (both + only_f),
                              "pct_of_index_flagged_also_FAO_damaged": 100 * both / (both + only_i)})
            if lab == "thr":
                cat = np.zeros((H, W), "uint8")  # 0 outside / unobserved, 1 neither, 2 only FAO, 3 only index, 4 both
                cat[obs & ~fa & ~idx], cat[obs & fa & ~idx], cat[obs & ~fa & idx], cat[obs & fa & idx] = 1, 2, 3, 4
                cats_by_win[win] = cat

    pd.DataFrame(rows).round(2).to_csv(os.path.join(OUT, "compare_unosat_governorates.csv"), index=False)
    pd.DataFrame(cell_rows).round(2).to_csv(os.path.join(OUT, "compare_unosat_agreement.csv"), index=False)
    pd.DataFrame(fp_info, columns=["window", "footprint_ha_raster", "observed_ha", "footprint_ha_outside_gov"]
                 ).round(1).to_csv(os.path.join(OUT, "compare_unosat_footprints.csv"), index=False)

    # ---- consistency check against damaged_area_strip.csv (WorldCover 40+10 mask)
    with rasterio.open(os.path.join(RAS, "worldcover_crop_tree.tif")) as s:
        wc = s.read(1) == 1
    ref = pd.read_csv(os.path.join(OUT, "damaged_area_strip.csv")).set_index("window")
    chk = []
    for win in WINDOWS:
        with rasterio.open(paths[win]) as s:
            z, n, d = s.read()
        zf = np.where(z == NODATA, np.nan, z / 100.0)
        o = wc & (n >= MIN_OBS) & (z != NODATA)
        for lab, t, col in [("thr", THR, "ha z<-1.31"), ("m2", -2.0, "ha z<-2")]:
            mine = (o & (zf < t)).sum() * 0.01
            chk.append({"window": win, "quantity": f"ha z<{t:.2f}", "rasters_ha": mine, "ee_csv_ha": ref.loc[win, col],
                        "diff_pct": 100 * (mine / ref.loc[win, col] - 1)})
        chk.append({"window": win, "quantity": "mask ha", "rasters_ha": wc.sum() * 0.01,
                    "ee_csv_ha": ref.loc[win, "cropland_ha"], "diff_pct": 100 * (wc.sum() * 0.01 / ref.loc[win, "cropland_ha"] - 1)})
        chk.append({"window": win, "quantity": "observed ha", "rasters_ha": o.sum() * 0.01,
                    "ee_csv_ha": ref.loc[win, "observed_ha"], "diff_pct": 100 * (o.sum() * 0.01 / ref.loc[win, "observed_ha"] - 1)})
    chk = pd.DataFrame(chk).round(2)
    chk.to_csv(os.path.join(OUT, "compare_unosat_consistency.csv"), index=False)
    print(chk.to_string(), flush=True)

    figures(cats_by_win, gov, match)
    write_md(match, pd.DataFrame(rows), pd.DataFrame(cell_rows), chk,
             pd.DataFrame(fp_info, columns=["window", "footprint_ha", "observed_ha", "footprint_ha_outside_gov"]))


# ---------------------------------------------------------------- 4. figures and markdown
def figures(cats, gov, match):
    cols = ["#ffffff", "#d9d9d9", "#e69f00", "#0072b2", "#b2182b"]
    cmap = ListedColormap(cols)
    ext = (X0, X0 + 10 * W, Y0 - 10 * H, Y0)
    for _, m in match.iterrows():
        fig, ax = plt.subplots(figsize=(7.5, 9.5))
        ax.imshow(cats[m.window], cmap=cmap, vmin=0, vmax=4, extent=ext, interpolation="nearest")
        gov.boundary.plot(ax=ax, color="k", lw=0.8)
        for _, g in gov.iterrows():
            p = g.geometry.representative_point()
            ax.annotate(g.adm2_name, (p.x, p.y), fontsize=9, ha="center", weight="bold",
                        bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
        b = gov.total_bounds
        ax.set_xlim(b[0] - 1000, b[2] + 1000)
        ax.set_ylim(b[1] - 1000, b[3] + 1000)
        x, y = b[0] + 500, b[1] + 500
        ax.plot([x, x + 5000], [y, y], "k", lw=4)
        ax.text(x + 2500, y + 400, "5 km", ha="center", fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_aspect("equal")
        ax.legend(handles=[Patch(fc=cols[4], ec="k", label="Both: FAO-UNOSAT damaged and index below expectation"),
                           Patch(fc=cols[2], ec="k", label="Only FAO-UNOSAT damaged"),
                           Patch(fc=cols[3], ec="k", label="Only index below expectation"),
                           Patch(fc=cols[1], ec="k", label="Neither"),
                           Patch(fc=cols[0], ec="k", label="Outside FAO-UNOSAT cropland footprint")],
                  loc="upper right", fontsize=8, framealpha=0.95)
        ax.set_title(f"{m.window}: index z < {THR:.2f} vs FAO-UNOSAT damaged cropland ({m.layer_date})", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f"agreement_{m.window}.png"), dpi=150)
        plt.close(fig)


def write_md(match, gv, ag, chk, fpi):
    def t(df):
        return df.to_markdown(index=False) if hasattr(df, "to_markdown") else df.to_string(index=False)
    try:
        import tabulate  # noqa: F401
    except ImportError:
        t = lambda df: "```\n" + df.to_string(index=False) + "\n```"  # noqa: E731
    g = gv[gv.governorate != "(outside governorates)"].copy()
    keep = ["window", "governorate", "observed_ha", "idx_ha_z<%.2f" % THR, "idx_pct_z<%.2f" % THR, "idx_ha_z<-2.00",
            "idx_pct_z<-2.00", "fao_damaged_ha", "fao_damaged_pct"]
    with open(os.path.join(OUT, "compare_unosat.md"), "w") as f:
        f.write("# Comparison with FAO-UNOSAT cropland damage\n\n"
                f"Footprint = union of both FAO-UNOSAT classes in the matched monthly layer. Index threshold {THR:.3f} "
                "(holdout), and -2. 'Observed' = footprint pixels with >= 3 clear observations. Pixels are 10 m, "
                "0.01 ha, EPSG:32636. Agreement, not accuracy: both products are satellite estimates.\n\n"
                "## Layer-to-window matching (layer closest to the last day of the window)\n\n" + t(match) + "\n\n"
                "## Footprint areas (ha)\n\n" + t(fpi.round(1)) + "\n\n"
                "## Per governorate and Strip-wide\n\n" + t(g[keep].round(1)) + "\n\n"
                "## Pixel-level agreement inside the footprint (ha)\n\n" + t(ag.round(1)) + "\n\n"
                "## Consistency check on the WorldCover mask (rasters vs damaged_area_strip.csv)\n\n" + t(chk) + "\n")


if __name__ == "__main__":
    main()
