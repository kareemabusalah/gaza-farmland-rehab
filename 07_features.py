"""Step 2 features: Sentinel-2 and Sentinel-1 composites on the shared 10 m grid (tiled computePixels, no Drive),
plus local 5x5 neighbourhood features. Caches under outputs/features/ (delete a file to recompute it).
Run (one process per EE raster, in parallel):  python 07_features.py s2_post   (also s2_pre, s1_2022, s1_2025)
Then:  python 07_features.py local     (neighbourhood features, footprint stats, README)
"""
import importlib
import json
import os
import sys
import time

import numpy as np
import rasterio
from scipy import ndimage

from common import ee, GAZA_GEOM

c5 = importlib.import_module("05_compare_unosat")  # reuse grid, fetch(), tile_boxes(), rast(), read_layer()
X0, Y0, W, H, TR, NODATA = c5.X0, c5.Y0, c5.W, c5.H, c5.TR, c5.NODATA

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs", "features")
TILES = os.path.join(OUT, "tiles")
CACHE = os.path.join(OUT, "cache")
os.makedirs(TILES, exist_ok=True)
os.makedirs(CACHE, exist_ok=True)

S2 = {"s2_post": ("2025-10-01", "2025-12-01"), "s2_pre": ("2022-10-01", "2022-12-01"),  # end exclusive
      "s2_spring23": ("2023-03-01", "2023-06-01")}  # last pre-war growing season (added 16 Nov; not in local()/README)
S1 = {"s1_2022": ("2022-09-01", "2022-12-01"), "s1_2025": ("2025-09-01", "2025-12-01")}
S2_BANDS = ["B2", "B3", "B4", "B8", "B11", "B12", "NDVI", "NDBI", "BSI", "n_clear"]
S1_BANDS = ["VV_x100", "VH_x100", "angle_x100", "n_scenes"]


# ---------------------------------------------------------------- EE images
def s2_image(a, b, region):
    cs = ee.ImageCollection("GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED")
    col = (ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED").filterBounds(region).filterDate(a, b)
           .linkCollection(cs, ["cs_cdf"])
           .map(lambda i: i.updateMask(i.select("cs_cdf").gte(0.6))))
    col = col.select(["B2", "B3", "B4", "B8", "B11", "B12"])
    med = col.median()
    n = col.select("B8").count().rename("n_clear")
    b2, b4, b8, b11 = med.select("B2"), med.select("B4"), med.select("B8"), med.select("B11")
    ndvi = med.normalizedDifference(["B8", "B4"]).rename("NDVI")
    ndbi = med.normalizedDifference(["B11", "B8"]).rename("NDBI")
    bsi = b11.add(b4).subtract(b8.add(b2)).divide(b11.add(b4).add(b8.add(b2))).rename("BSI")
    idx = ee.Image.cat([ndvi, ndbi, bsi]).multiply(1e4).round()
    img = ee.Image.cat([med.round(), idx, n])
    return img.clamp(-32767, 32767).toInt16().unmask(NODATA)


def pick_orbit():
    """Relative orbit with full Strip coverage in both periods and the most scenes (max of the min over periods)."""
    def col(a, b):
        return (ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(GAZA_GEOM).filterDate(a, b)
                .filter(ee.Filter.eq("instrumentMode", "IW"))
                .filter(ee.Filter.eq("transmitterReceiverPolarisation", ["VV", "VH"])))
    info = {}
    for k, (a, b) in S1.items():
        c = col(a, b)
        hist = c.aggregate_histogram("relativeOrbitNumber_start").getInfo()
        for o in hist:
            co = c.filter(ee.Filter.eq("relativeOrbitNumber_start", int(float(o))))
            cov = GAZA_GEOM.intersection(co.geometry(1), 100).area(100).divide(GAZA_GEOM.area(100)).getInfo()
            ang = co.select("angle").mean().reduceRegion(ee.Reducer.mean(), GAZA_GEOM, 100, maxPixels=1e9).getInfo()
            info.setdefault(int(float(o)), {})[k] = {
                "scenes": hist[o], "coverage_frac": round(cov, 4), "mean_incidence_deg": round(ang["angle"], 2),
                "pass": co.aggregate_histogram("orbitProperties_pass").getInfo(),
                "platform": co.aggregate_histogram("platform_number").getInfo()}
    ok = {o: min(v[k]["scenes"] for k in S1) for o, v in info.items()
          if len(v) == 2 and all(v[k]["coverage_frac"] >= 0.999 for k in S1)}
    best = max(ok, key=ok.get)
    return best, info


def s1_image(a, b, region, orbit):
    col = (ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(region).filterDate(a, b)
           .filter(ee.Filter.eq("instrumentMode", "IW"))
           .filter(ee.Filter.eq("transmitterReceiverPolarisation", ["VV", "VH"]))
           .filter(ee.Filter.eq("relativeOrbitNumber_start", orbit)))
    vv_vh = col.select(["VV", "VH"]).median().focalMedian(1, "square", "pixels")  # 3x3
    ang = col.select("angle").mean()
    n = col.select("VV").count().rename("n_scenes")
    img = ee.Image.cat([vv_vh.multiply(100).round(), ang.multiply(100).round(), n])
    return img.clamp(-32767, 32767).toInt16().unmask(NODATA)


# ---------------------------------------------------------------- tiled download
def mosaic(name, make_img, nb, bands):
    path = os.path.join(OUT, f"{name}.tif")
    if os.path.exists(path):
        return path
    os.makedirs(os.path.join(TILES, name), exist_ok=True)
    full = np.full((nb, H, W), NODATA, dtype="int16")
    boxes = c5.tile_boxes()
    print(f"{name}: {len(boxes)} tiles", flush=True)
    t0 = time.time()
    for c, r, w, h in boxes:  # one thread: threads and bigger tiles failed in step 5
        tp = os.path.join(TILES, name, f"c{c}_r{r}.npy")
        if os.path.exists(tp):
            a = np.load(tp)
        else:
            t1 = time.time()
            a = c5.fetch(make_img(c5.region_geom(c, r, w, h)), c, r, w, h)
            np.save(tp, a)
            print(f"  {name} tile c{c} r{r} done in {time.time() - t1:.0f}s", flush=True)
        full[:, r:r + h, c:c + w] = a
    with rasterio.open(path, "w", driver="GTiff", height=H, width=W, count=nb, dtype="int16", crs="EPSG:32636",
                       transform=TR, nodata=NODATA, compress="deflate", tiled=True) as dst:
        dst.write(full)
        for i, n in enumerate(bands, 1):
            dst.set_band_description(i, n)
    print(f"{name} done, {time.time() - t0:.0f}s total", flush=True)
    return path


def download(name):
    if name in S2:
        mosaic(name, lambda reg: s2_image(*S2[name], reg), len(S2_BANDS), S2_BANDS)
    else:
        orbit, info = pick_orbit()
        json.dump({"chosen_orbit": orbit, "orbits": info}, open(os.path.join(OUT, "s1_orbit_check.json"), "w"), indent=1)
        print("S1 orbit", orbit, flush=True)
        mosaic(name, lambda reg: s1_image(*S1[name], reg, orbit), len(S1_BANDS), S1_BANDS)


# ---------------------------------------------------------------- footprint (FAO-UNOSAT July 2025 layer, latest date)
def footprint():
    p = os.path.join(CACHE, "fao_footprint.npz")
    if not os.path.exists(p):
        lt = c5.layer_table()
        lay = c5.read_layer(lt.layer.iloc[-1])
        fp = c5.rast(lay.geometry)  # ponytail: rasterise both classes, no shapely union
        dam = c5.rast(lay[lay.Class == "Damaged cropland"].geometry) & fp
        np.savez_compressed(p, fp=fp.astype("uint8"), dam=dam.astype("uint8"), layer=lt.layer.iloc[-1])
    z = np.load(p)
    return z["fp"].astype(bool), z["dam"].astype(bool), str(z["layer"])


# ---------------------------------------------------------------- local part
def focal(x, valid, k=5):
    """k x k mean and SD over valid pixels only (NaN where the window has none)."""
    v = valid.astype("float64")
    x0 = np.where(valid, x, 0.0)
    cnt = ndimage.uniform_filter(v, k, mode="constant") * k * k
    m1 = ndimage.uniform_filter(x0, k, mode="constant") * k * k
    m2 = ndimage.uniform_filter(x0 ** 2, k, mode="constant") * k * k
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = m1 / cnt
        sd = np.sqrt(np.maximum(m2 / cnt - mean ** 2, 0))
    bad = cnt < 0.5
    return np.where(bad, np.nan, mean), np.where(bad, np.nan, sd)


def read(name):
    with rasterio.open(os.path.join(OUT, f"{name}.tif")) as s:
        return s.read()


def local():
    fp, dam, layer = footprint()
    post, pre = read("s2_post"), read("s2_pre")
    s1a, s1b = read("s1_2022"), read("s1_2025")
    # neighbourhood features of post-war NDVI, BSI (S2 post, x1e4) and VV (S1 2025, x100)
    srcs = {"NDVI": (post[6], 1e4), "BSI": (post[8], 1e4), "VV": (s1b[0], 100)}
    outb, names = [], []
    for k, (a, sc) in srcs.items():
        valid = a != NODATA
        mean, sd = focal(a.astype("float64"), valid)
        for nm, arr in ((f"{k}_mean5", mean), (f"{k}_sd5", sd)):
            outb.append(np.where(np.isnan(arr), NODATA, np.round(arr)).astype("int16"))
            names.append(nm + ("_x100" if k == "VV" else "_x1e4"))
    path = os.path.join(OUT, "nbr5_post.tif")
    with rasterio.open(path, "w", driver="GTiff", height=H, width=W, count=len(outb), dtype="int16", crs="EPSG:32636",
                       transform=TR, nodata=NODATA, compress="deflate", tiled=True) as dst:
        dst.write(np.stack(outb))
        for i, n in enumerate(names, 1):
            dst.set_band_description(i, n)

    # footprint stats
    rows = []
    nfp = fp.sum()
    for name, arr, nb in [("s2_post", post, 9), ("s2_pre", pre, 9), ("s1_2022", s1a, 3), ("s1_2025", s1b, 3)]:
        n = arr[nb]
        nv = n[fp]
        gap_any = (arr[:nb][:, fp] == NODATA).any(axis=0)
        rows.append(dict(name=name, footprint_px=int(nfp), median_n=float(np.median(nv)), p10_n=float(np.percentile(nv, 10)),
                         min_n=int(nv.min()), px_n0=int((nv == 0).sum()), px_n_lt3=int((nv < 3).sum()),
                         px_any_band_nodata=int(gap_any.sum()), pct_gap=round(100 * gap_any.mean(), 3)))
    # S1 geometry check: pixel-wise incidence angle, 2025 minus 2022, over the footprint
    both = fp & (s1a[2] != NODATA) & (s1b[2] != NODATA)
    d = (s1b[2][both].astype(float) - s1a[2][both]) / 100
    ang = dict(mean_diff_deg=float(d.mean()), p95_abs_diff_deg=float(np.percentile(np.abs(d), 95)),
               max_abs_diff_deg=float(np.abs(d).max()), mean_2022=float(s1a[2][both].mean() / 100),
               mean_2025=float(s1b[2][both].mean() / 100))
    json.dump({"layer": layer, "stats": rows, "angle_check": ang}, open(os.path.join(OUT, "footprint_stats.json"), "w"), indent=1)
    write_readme(rows, ang, layer, int(nfp))
    for r in rows:
        print(r, flush=True)
    print(ang, flush=True)


def write_readme(rows, ang, layer, nfp):
    oc = json.load(open(os.path.join(OUT, "s1_orbit_check.json")))
    orb = oc["chosen_orbit"]
    st = {r["name"]: r for r in rows}
    lines = ["# Step 2 feature rasters", "",
             "Generated by `07_features.py`. All rasters are int16 GeoTIFF, EPSG:32636, 10 m, size 3350 x 4350 px, origin "
             "(615800, 3496800), identical to `outputs/damage/rasters/index_*.tif`. **Nodata = -32768 in every band.** "
             "Float value = stored value / scale in the band name.", "",
             "## Files", "",
             "| File | Bands (in order) | Scale | Dates |", "|---|---|---|---|",
             "| `s2_post.tif` | B2, B3, B4, B8, B11, B12, NDVI, NDBI, BSI, n_clear | B* are SR digital numbers (reflectance x 10000, as in S2_SR_HARMONIZED); indices x 10000; n_clear = count | 2025-10-01 to 2025-11-30 |",
             "| `s2_pre.tif` | same as above | same | 2022-10-01 to 2022-11-30 |",
             f"| `s1_2022.tif` | VV_x100, VH_x100, angle_x100, n_scenes | dB x 100; incidence angle degrees x 100; count | 2022-09-01 to 2022-11-30, relative orbit {orb} |",
             f"| `s1_2025.tif` | same | same | 2025-09-01 to 2025-11-30, relative orbit {orb} |",
             "| `s2_spring23.tif` | same as `s2_post.tif` | same | 2023-03-01 to 2023-05-31, the last pre-war growing season. Added 16 Nov 2026 with `python 07_features.py s2_spring23`; tested as extra classifier features (`16_classify.py`, set `S2+S1+spr`) and not adopted. Not included in the gap table below. |",
             "| `nbr5_post.tif` | NDVI_mean5_x1e4, NDVI_sd5_x1e4, BSI_mean5_x1e4, BSI_sd5_x1e4, VV_mean5_x100, VV_sd5_x100 | as named | post-war NDVI, BSI (`s2_post`) and VV (`s1_2025`) |", "",
             "Change features (post minus pre) are not stored; compute locally, masking nodata first. For S2 use the same "
             "band in `s2_post` and `s2_pre`; for S1 use `s1_2025` minus `s1_2022`.", "",
             "## Method", "",
             "- S2: `COPERNICUS/S2_SR_HARMONIZED` joined to Cloud Score+ (`GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED`), pixels kept where "
             "`cs_cdf >= 0.6`, per-band median. NDVI = (B8-B4)/(B8+B4); NDBI = (B11-B8)/(B11+B8); BSI = ((B11+B4)-(B8+B2))/((B11+B4)+(B8+B2)). "
             "Indices are computed from the median bands (not medians of per-image indices). `n_clear` = number of clear B8 observations.",
             f"- S1: `COPERNICUS/S1_GRD`, IW, VV+VH, values already in dB, relative orbit {orb} only, median over time, then a 3x3 focal "
             "median of the composite (applied on the 10 m output grid). `angle` = mean incidence angle of the scenes. "
             "No terrain correction or border-noise removal beyond what GRD ships with.",
             "- Neighbourhood: 5x5 window including the centre pixel, over valid pixels only (nodata ignored, NaN->nodata if window empty). "
             "SD is the population SD within the window.",
             f"- Footprint = FAO-UNOSAT cropland layer `{layer}` (both classes), rasterised on this grid: {nfp:,} px ({nfp / 100:,.0f} ha).", "",
             "## Sentinel-1 orbit choice", "",
             f"Relative orbit **{orb}** was chosen. Candidates (scenes / union footprint covers Strip / mean incidence angle over the Strip):", "",
             "| Orbit | Pass | 2022 scenes | 2025 scenes | 2022 cover | 2025 cover | angle 2022 | angle 2025 | platforms 2022 / 2025 |", "|---|---|---|---|---|---|---|---|---|"]
    for o, v in sorted(oc["orbits"].items(), key=lambda kv: int(kv[0])):
        a, b = v["s1_2022"], v["s1_2025"]
        lines.append(f"| {o} | {list(a['pass'])[0]} | {a['scenes']:.0f} | {b['scenes']:.0f} | {a['coverage_frac']} | {b['coverage_frac']} | "
                     f"{a['mean_incidence_deg']} | {b['mean_incidence_deg']} | {a['platform']} / {b['platform']} |")
    lines += ["", f"Pixel-wise incidence angle over the footprint, 2025 minus 2022: mean {ang['mean_diff_deg']:.3f} deg, 95th percentile of |diff| "
              f"{ang['p95_abs_diff_deg']:.2f} deg, max {ang['max_abs_diff_deg']:.2f} deg (means {ang['mean_2022']:.2f} and {ang['mean_2025']:.2f}). "
              "Same orbit, same pass direction, same geometry in both periods. Caveat: the 2025 scenes mix Sentinel-1A and Sentinel-1C "
              "(S1B ended in Dec 2021, so 2022 is S1A only). Radiometric differences between S1A and S1C were not checked. "
              "Ascending orbit 160 has a steep incidence (about 44.7 deg), lower backscatter than the 33-35 deg orbits.", "",
              "## Clear observations behind each composite (FAO-UNOSAT footprint)", "",
              "| Composite | Median n | 10th percentile n | Min n | Px with n = 0 | Px with n < 3 | Px with any band nodata | % footprint with gap |",
              "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['name']} | {r['median_n']:.0f} | {r['p10_n']:.0f} | {r['min_n']} | {r['px_n0']:,} | {r['px_n_lt3']:,} | "
                     f"{r['px_any_band_nodata']:,} | {r['pct_gap']} |")
    lines += ["", "n is the number of S2 clear observations (cs_cdf >= 0.6) or S1 scenes per pixel. A median of few observations is noisy; "
              "pixels with n < 3 should be treated as weak. Gaps (n = 0 / nodata) are listed above; any composite with a non-zero count has "
              "gaps inside the footprint and those pixels carry nodata in the features."]
    open(os.path.join(OUT, "README.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "local"
    if arg == "local":
        local()
    else:
        download(arg)
