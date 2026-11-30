"""Step 4: weighted rehabilitation suitability score on 1 ha blocks of the FAO-UNOSAT cropland footprint.
Run:  python -I 09_suitability.py ee      (once: Step 1 harmonic coefficients from Earth Engine, tiled, cached)
      python -I 09_suitability.py         (criteria, score, tables, sensitivity, plots; local only)
      python -I 09_suitability.py --condition path\\to\\condition.tif   (Step 2 classes 0-3 replace the proxy)
      python -I 09_suitability.py check   (self-check of the weighting / normalisation logic only)
Outputs in outputs/suitability/. Choices and reasons: notes_step4.md.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import glob  # noqa: E402
import importlib  # noqa: E402
import json  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import geopandas as gpd  # noqa: E402
import rasterio  # noqa: E402
from rasterio import features  # noqa: E402
from scipy import ndimage, stats  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

warnings.filterwarnings("ignore")
f7 = importlib.import_module("07_features")  # grid, footprint(), tiled mosaic(), read()
c5, base = f7.c5, f7.c5.base
H, W, X0, Y0, NODATA, TR = f7.H, f7.W, f7.X0, f7.Y0, f7.NODATA, f7.TR
OUT = os.path.join(HERE, "outputs", "suitability")
DATA = os.path.join(HERE, "data")
os.makedirs(OUT, exist_ok=True)
COEF = ["const", "t", "cos1", "sin1", "cos2", "sin2"]

B = 10                      # block = 10 x 10 px = 1 ha
MIN_FP_PX = 25              # block kept if >= 25% of it is footprint
THR = -1.31                 # Step 1 headline threshold (autumn 2025)
FLOOR = 0.12                # bare-soil NDVI floor for the vegetation-remaining ratio (notes_regrowth Q3)
BLDG_FULL_M = 100           # distance to a destroyed/severe building point at which the debris penalty ends
BLDG_R, GH_R = 20, 25       # m: point buffers standing in for rubble (class 2) / greenhouse (class 3) pixels
ROAD_FULL_M, ROAD_ZERO_M = 100, 1000
WATER_FULL_M, WATER_ZERO_M = 250, 2000
EXCLUDE_BUFFER = 300        # m, OCHA Oct 2023 band treated as a hard constraint (baseline)
WEIGHTS = {"condition": 0.35, "productivity": 0.25, "veg_remaining": 0.20, "road": 0.20}
COND_CLASS_SCORE = {0: 1.0, 1: 1.0, 2: 0.0, 3: 0.5}   # intact, cleared, rubble/structures, greenhouse
STRATA = {0: "outside footprint / too small", 1: "ranked", 2: "clearance first", 3: "greenhouse (rebuild)",
          4: "excluded: OCHA 300 m band", 5: "not damaged"}


# ---------------------------------------------------------------- EE: Step 1 harmonic coefficients
def coef_image(region):
    """Same fit as Step 1 (2017 to Sep 2023, clamped trend), coefficients x 1e4."""
    coef = base.fit_ee(base.s2_daily(region, base.FIT_START, base.FIT_END))
    return coef.select(COEF).multiply(1e4).round().clamp(-32767, 32767).toInt16().unmask(NODATA)


def download_coef():
    f7.OUT, f7.TILES = OUT, os.path.join(OUT, "tiles")  # ponytail: reuse 07's tiled mosaic, pointed at this folder
    os.makedirs(f7.TILES, exist_ok=True)
    return f7.mosaic("harmonic_coef", coef_image, len(COEF), [c + "_x1e4" for c in COEF])


# ---------------------------------------------------------------- the scoring logic (pure functions, self-checked)
def ramp(x, lo, hi):
    """Linear 0..1 between lo and hi, clipped. lo > hi gives a decreasing criterion. NaN stays NaN."""
    return np.clip((np.asarray(x, float) - lo) / (hi - lo), 0, 1)


def renorm(w):
    s = sum(w.values())
    return {k: v / s for k, v in w.items()}


def perturb(w, k, f):
    """Multiply weight k by f, renormalise all to sum 1."""
    return renorm({j: v * (f if j == k else 1) for j, v in w.items()})


def score(crit, w):
    """Weighted linear combination of 0..1 criteria (dict of equal-length arrays); weights renormalised."""
    w = renorm({k: v for k, v in w.items() if v > 0})
    return sum(w[k] * crit[k] for k in w)


def top_decile(s, area, frac=0.10):
    """Boolean mask of the highest-scoring units that together hold the top `frac` of the area."""
    o = np.argsort(-s, kind="stable")
    cum = np.cumsum(area[o])
    m = np.zeros(len(s), bool)
    m[o[cum <= frac * area.sum()]] = True
    return m


def retention(base_top, new_top, area):
    """Share of the baseline top-decile area that is still top decile."""
    return float(area[base_top & new_top].sum() / area[base_top].sum())


def self_check():
    assert np.allclose(ramp([0, 5, 10, 20, -1], 0, 10), [0, .5, 1, 1, 0])
    assert np.allclose(ramp([100, 550, 1000, 2000], 1000, 100), [1, .5, 0, 0])   # decreasing (distance)
    assert np.isnan(ramp([np.nan], 0, 1)[0])
    w = perturb(WEIGHTS, "condition", 1.5)
    assert abs(sum(w.values()) - 1) < 1e-12 and w["condition"] > WEIGHTS["condition"]
    assert np.isclose(w["road"] / w["productivity"], WEIGHTS["road"] / WEIGHTS["productivity"])  # others keep ratios
    crit = {"a": np.array([1., 0, .5]), "b": np.array([0., 1, .5])}
    assert np.allclose(score(crit, {"a": 3, "b": 1}), [.75, .25, .5])                 # renormalised 3:1
    assert np.allclose(score(crit, {"a": 1, "b": 0}), crit["a"])                     # zero weight drops out
    s = np.array([.9, .1, .5, .7, .3, .8, .2, .6, .4, 1.0])
    a = np.ones(10)
    t = top_decile(s, a)
    assert t.sum() == 1 and t[9] and retention(t, t, a) == 1.0
    assert top_decile(s, a, 0.3).sum() == 3 and retention(t, top_decile(-s, a), a) == 0.0
    rng = np.random.default_rng(0)
    cr = {k: rng.random(1000) for k in WEIGHTS}
    sc = score(cr, WEIGHTS)
    assert sc.min() >= 0 and sc.max() <= 1
    print("self-check passed", flush=True)


# ---------------------------------------------------------------- inputs on the grid
def blocks(a):
    return a.reshape(H // B, B, W // B, B)


def bsum(a):
    return blocks(a.astype("float64")).sum(axis=(1, 3))


def bmean(x, valid):
    """Block mean of x over valid pixels; NaN if none."""
    n = bsum(valid)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, bsum(np.where(valid, x, 0)) / n, np.nan)


def paint(bvals, mask, fill=np.nan):
    """Block values back onto the 10 m grid, only where mask is True."""
    a = np.repeat(np.repeat(bvals, B, axis=0), B, axis=1)
    return np.where(mask, a, fill)


def dist_m(mask):
    """Euclidean distance (m) from every pixel to the nearest True pixel."""
    return (ndimage.distance_transform_edt(~mask) * 10.0).astype("float32")


def pts_raster(gdf):
    r = np.zeros((H, W), bool)
    c = ((gdf.geometry.x - X0) // 10).astype(int).to_numpy()
    rr = ((Y0 - gdf.geometry.y) // 10).astype(int).to_numpy()
    ok = (c >= 0) & (c < W) & (rr >= 0) & (rr < H)
    r[rr[ok], c[ok]] = True
    return r


def harmonic(coef, dates):
    """Mean expected NDVI over `dates` (clamped trend, as in Step 1) from the coefficient bands."""
    t = np.array([base.t_years(d) for d in dates])
    X = base.design(t, base.TREND, base.FIT_END)            # n_dates x 6, same columns as COEF
    return coef @ X.T.astype("float32")                     # pixels x n_dates


def load_inputs():
    fp, dam, layer = f7.footprint()
    with rasterio.open(os.path.join(HERE, "outputs", "damage", "rasters", "index_autumn2025.tif")) as s:
        z, n, d = s.read()
    obs = (z != NODATA) & (n >= c5.MIN_OBS)
    zf = np.where(obs, z / 100.0, np.nan)
    df = np.where(obs, d / 1e4, np.nan)
    s1a, s1b = f7.read("s1_2022"), f7.read("s1_2025")
    v1 = (s1a[0] != NODATA) & (s1b[0] != NODATA)
    dvv = np.where(v1, (s1b[0].astype(float) - s1a[0]) / 100.0, np.nan)

    with rasterio.open(os.path.join(OUT, "harmonic_coef.tif")) as s:
        cf = s.read()
    cvalid = fp & (cf != NODATA).all(axis=0)
    coef = cf[:, cvalid].T.astype("float32") / 1e4
    prewar_year = pd.date_range("2022-10-01", "2023-09-30", freq="7D")
    exp_year = harmonic(coef, prewar_year)
    exp_aut = harmonic(coef, pd.date_range("2025-10-01", "2025-11-30", freq="D")).mean(axis=1)
    prod_mean = np.full((H, W), np.nan)
    prod_peak = np.full((H, W), np.nan)
    e_aut = np.full((H, W), np.nan)
    prod_mean[cvalid], prod_peak[cvalid], e_aut[cvalid] = exp_year.mean(axis=1), exp_year.max(axis=1), exp_aut

    gov = gpd.read_file(c5.GOV).to_crs(32636)
    gid = features.rasterize([(g, i + 1) for i, g in enumerate(gov.geometry)], out_shape=(H, W), transform=TR,
                             fill=0, dtype="uint8")
    _, (ir, ic) = ndimage.distance_transform_edt(gid == 0, return_indices=True)
    gid = gid[ir, ic]                                        # nearest governorate everywhere

    bpath = glob.glob(os.path.join(DATA, "unosat_cda", "*", "*.gdb"))[0]
    b = gpd.read_file(bpath, layer="Damage_Sites_GazaStrip_20251011", columns=["Main_Damage_Site_Class_14"]).to_crs(32636)
    bld = pts_raster(b[b.Main_Damage_Site_Class_14.isin([1, 2])])   # 1 destroyed, 2 severe (coding inferred, data/README)
    ghp = glob.glob(os.path.join(DATA, "unosat_cropland", "FAO-PAL-013*", "*.gdb"))[0]
    gh = pts_raster(gpd.read_file(ghp, layer="Damage_Sites_Greenhouse_DA_GazaStrip_20241223").to_crs(32636))

    roads = gpd.read_file(os.path.join(DATA, "osm", "roads.gpkg"), columns=["highway"]).to_crs(32636)
    main = roads[roads.highway.isin(["primary", "secondary", "tertiary", "unclassified", "primary_link",
                                     "secondary_link", "tertiary_link"])]
    road_px = c5.rast(main.geometry).astype(bool)
    water = gpd.read_file(os.path.join(DATA, "osm", "water.gpkg")).to_crs(32636)
    water = water[water.man_made.isin(["water_well", "pumping_station", "reservoir_covered", "water_tower"])]
    water_px = pts_raster(water.set_geometry(water.geometry.centroid))

    buf = gpd.read_file(os.path.join(DATA, "ocha_access", "buffers4",
                                     "Closed_and_access_restricted_areas_GazaStrip_cleaned4.shp")).to_crs(32636)
    in300 = c5.rast(buf[buf.BUFF_DIST == 300].geometry).astype(bool)
    in1000 = c5.rast(buf[buf.BUFF_DIST == 1000].geometry).astype(bool)
    # land border = Strip outline where it touches the OCHA perimeter band (the coast has no band)
    outline = gov.union_all().boundary.intersection(buf.union_all().buffer(200))
    d_border = dist_m(c5.rast([outline]).astype(bool))

    return dict(fp=fp, dam=dam, layer=layer, z=zf, d=df, dvv=dvv, prod_mean=prod_mean, prod_peak=prod_peak, e_aut=e_aut,
                gid=gid, gov_names=gov.adm2_name.tolist(), d_bld=dist_m(bld), d_gh=dist_m(gh), d_road=dist_m(road_px),
                d_water=dist_m(water_px), in300=in300, in1000=in1000, d_border=d_border, cvalid=cvalid,
                n_bld_pts=int(bld.sum()), n_gh_pts=int(gh.sum()), n_water=len(water))


def access_proxy(inp):
    """Jun 2026 accessible / not, from the calibrated distance-to-land-border proxy (notes_regrowth Q1), recalibrated
    here on footprint pixels so that each governorate's share beyond the line equals the FAO-UNOSAT-derived share."""
    cal = pd.read_csv(os.path.join(HERE, "outputs", "regrowth", "access_calibration.csv")).set_index("gov")
    thr = {}
    acc = np.zeros((H, W), bool)
    for i, g in enumerate(inp["gov_names"], 1):
        m = inp["fp"] & (inp["gid"] == i)
        thr[g] = float(np.quantile(inp["d_border"][m], 1 - cal.loc[g, "share_jun26_scaled"]))
        acc |= m & (inp["d_border"] > thr[g])
    return acc, thr, cal


# ---------------------------------------------------------------- criteria (per pixel 0..1, then block means)
def criteria(inp, cond_path=None):
    fp = inp["fp"]
    px = {}
    if cond_path:
        with rasterio.open(cond_path) as s:
            cl = s.read(1)
            assert cl.shape == (H, W) and s.transform == TR, "condition raster must be on the shared grid"
        cvalid = fp & np.isin(cl, list(COND_CLASS_SCORE))
        lut = np.full(256, np.nan)
        for k, v in COND_CLASS_SCORE.items():
            lut[k] = v
        px["condition"] = (np.where(cvalid, lut[np.clip(cl, 0, 255)], np.nan), cvalid)
        inp["cond_class"] = np.where(cvalid, cl, 255)
    else:
        # proxy: (a) no rise in radar backscatter since 2022, (b) distance from destroyed/severe building points
        vv_score = ramp(inp["dvv"], P["dvv_p95"], 0.0)               # <= 0 dB -> 1, >= p95 of rises -> 0
        bld_score = ramp(inp["d_bld"], 0.0, BLDG_FULL_M)
        ok = fp & ~np.isnan(vv_score)
        px["condition"] = (0.5 * np.nan_to_num(vv_score) + 0.5 * bld_score, ok)
    px["productivity"] = (ramp(inp["prod_mean"], P["prod_p05"], P["prod_p95"]), fp & inp["cvalid"])
    px["productivity_peak"] = (ramp(inp["prod_peak"], P["peak_p05"], P["peak_p95"]), fp & inp["cvalid"])
    # vegetation remaining in autumn 2025 vs the pre-war expectation, above bare soil (Pickell-style ratio)
    den = inp["e_aut"] - FLOOR
    informative = fp & (den >= 0.05) & ~np.isnan(inp["d"])
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (inp["e_aut"] + inp["d"] - FLOOR) / den
    px["veg_remaining"] = (np.clip(r, 0, 1), informative)
    px["road"] = (ramp(inp["d_road"], ROAD_ZERO_M, ROAD_FULL_M), fp)
    px["water_osm"] = (ramp(inp["d_water"], WATER_ZERO_M, WATER_FULL_M), fp)
    return {k: bmean(np.nan_to_num(v), ok) for k, (v, ok) in px.items()}, {k: v[1] for k, v in px.items()}


def strata(inp, cond_path):
    fp = inp["fp"]
    nfp = bsum(fp)
    damaged = fp & (inp["dam"] | (inp["z"] < THR))
    keep = nfp >= MIN_FP_PX
    st = np.zeros(nfp.shape, "uint8")
    st[keep] = 1
    st[keep & (bsum(damaged) / np.maximum(nfp, 1) < 0.5)] = 5
    if cond_path:
        c = inp["cond_class"]
        st[keep & (st == 1) & (bsum(c == 3) / np.maximum(nfp, 1) >= 0.5)] = 3
        st[keep & (st == 1) & (bsum(c == 2) / np.maximum(nfp, 1) >= 0.5)] = 2
    else:
        # same majority rule as for the class raster, with point buffers standing in for class 3 / class 2 pixels
        st[keep & (st == 1) & (bsum(fp & (inp["d_gh"] <= GH_R)) / np.maximum(nfp, 1) >= 0.5)] = 3
        st[keep & (st == 1) & (bsum(fp & (inp["d_bld"] <= BLDG_R)) / np.maximum(nfp, 1) >= 0.5)] = 2
    st[keep & (bsum(fp & inp["in300"]) / np.maximum(nfp, 1) >= 0.5)] = 4      # constraint overrides everything
    return st, nfp


# ---------------------------------------------------------------- outputs
def write_tif(name, arr, dtype="float32", nodata=-9999.0):
    a = np.where(np.isnan(arr), nodata, arr).astype(dtype) if dtype.startswith("float") else arr.astype(dtype)
    with rasterio.open(os.path.join(OUT, name), "w", driver="GTiff", height=H, width=W, count=1, dtype=dtype,
                       crs="EPSG:32636", transform=TR, nodata=nodata, compress="deflate", tiled=True) as dst:
        dst.write(a, 1)


P = {}  # data-derived anchors, filled in main() and written to anchors.json


def main(cond_path=None):
    self_check()
    inp = load_inputs()
    fp = inp["fp"]
    dam_px = fp & (inp["dam"] | (inp["z"] < THR))
    rises = inp["dvv"][dam_px & (inp["dvv"] > 0)]
    P.update(dvv_p95=float(np.nanpercentile(rises, 95)),
             prod_p05=float(np.nanpercentile(inp["prod_mean"][fp], 5)), prod_p95=float(np.nanpercentile(inp["prod_mean"][fp], 95)),
             peak_p05=float(np.nanpercentile(inp["prod_peak"][fp], 5)), peak_p95=float(np.nanpercentile(inp["prod_peak"][fp], 95)))
    cb, okpx = criteria(inp, cond_path)
    st, nfp = strata(inp, cond_path)
    acc, acc_thr, cal = access_proxy(inp)
    gid_b = np.argmax(np.stack([bsum(fp & (inp["gid"] == i)) for i in range(1, 6)]), axis=0)
    names = inp["gov_names"]

    R = st == 1
    area = nfp[R] / 100.0                                                    # ha of footprint per block
    imputed = {}
    for k in cb:                                                             # blocks with no valid pixel: median
        v = cb[k]
        miss = R & np.isnan(v)
        imputed[k] = int(miss.sum())
        v[miss] = np.nanmedian(v[R])
    C = {k: v[R] for k, v in cb.items()}
    s0 = score(C, WEIGHTS)
    top0 = top_decile(s0, area)

    # ---- rasters (block values painted on footprint pixels)
    pmask = fp & paint(R, fp, False).astype(bool)
    sc_b = np.full(st.shape, np.nan)
    sc_b[R] = s0
    write_tif("score.tif", paint(sc_b, pmask))
    for k in cb:
        write_tif(f"crit_{k}.tif", paint(np.where(R, cb[k], np.nan), pmask))
    write_tif("strata.tif", paint(st, fp, 0), "uint8", 0)
    td_b = np.zeros(st.shape, bool)
    td_b[R] = top0
    write_tif("top_decile.tif", paint(td_b, fp, 0), "uint8", 255)

    # ---- per-block table
    rr, cc = np.nonzero(R)
    acc_b = bsum(fp & acc)[R] / nfp[R]
    band_b = bsum(fp & inp["in1000"])[R] / nfp[R]
    blk = pd.DataFrame({"block_row": rr, "block_col": cc, "x_centre": X0 + (cc * B + B / 2) * 10,
                        "y_centre": Y0 - (rr * B + B / 2) * 10, "governorate": [names[i] for i in gid_b[R]],
                        "footprint_ha": area, "score": s0, "top_decile": top0,
                        "accessible_jun26_proxy": acc_b >= 0.5, "in_ocha_1km_band": band_b >= 0.5, **C})
    blk["rank"] = blk.score.rank(ascending=False, method="first").astype(int)

    # ---- sensitivity: each weight x0.5 and x1.5, renormalised; plus alternative definitions
    scen = {}
    for k in WEIGHTS:
        for f in (0.5, 1.5):
            scen[f"{k} x{f}"] = perturb(WEIGHTS, k, f)
    alt = {"equal weights": {k: 1 for k in WEIGHTS},
           "productivity = pre-war peak": {**{k: v for k, v in WEIGHTS.items() if k != "productivity"},
                                           "productivity_peak": WEIGHTS["productivity"]},
           "add OSM water (w 0.15)": {**WEIGHTS, "water_osm": 0.15 / 0.85}}
    rows, in_top = [], top0.astype(int)
    for name, w in {**scen, **alt}.items():
        s = score(C, w)
        t = top_decile(s, area)
        in_top += t if name in scen else 0
        rows.append({"scenario": name, "kind": "weight +-50%" if name in scen else "alternative",
                     **{f"w_{k}": round(v, 3) for k, v in renorm(w).items()},
                     "spearman_vs_baseline": stats.spearmanr(s0, s).statistic, "top_decile_retained": retention(top0, t, area)})
    # constraint alternative: exclude the whole OCHA 1 km band -> retention among baseline top blocks outside it
    keep1k = ~blk.in_ocha_1km_band.to_numpy()
    t1k = np.zeros(len(s0), bool)
    t1k[keep1k] = top_decile(s0[keep1k], area[keep1k])
    rows.append({"scenario": "exclude whole OCHA 1 km band", "kind": "alternative",
                 "spearman_vs_baseline": 1.0, "top_decile_retained": retention(top0, t1k, area)})
    sens = pd.DataFrame(rows)
    blk["n_weight_scenarios_top_decile"] = in_top                        # 0..9 (baseline + 8 perturbations)
    robust_b = np.full(st.shape, -1)
    robust_b[R] = in_top
    write_tif("robust_top_decile_count.tif", paint(robust_b, fp, -1), "int16", -1)

    # ---- tables
    gt = []
    for gi, g in enumerate(names):
        sel = (gid_b == gi)
        b = blk[blk.governorate == g]
        row = {"governorate": g, "footprint_ha_in_blocks": nfp[sel & (st > 0)].sum() / 100}
        for code in (1, 2, 3, 4, 5):
            row[f"ha_{STRATA[code]}"] = nfp[sel & (st == code)].sum() / 100
        row.update(mean_score=b.score.mean(), median_score=b.score.median(), top_decile_ha=b.footprint_ha[b.top_decile].sum(),
                   robust_top_ha_all9=b.footprint_ha[b.n_weight_scenarios_top_decile == 9].sum(),
                   top_decile_ha_accessible_proxy=b.footprint_ha[b.top_decile & b.accessible_jun26_proxy].sum(),
                   top_decile_ha_in_1km_band=b.footprint_ha[b.top_decile & b.in_ocha_1km_band].sum())
        row["share_of_ranked_in_top_decile"] = row["top_decile_ha"] / max(b.footprint_ha.sum(), 1e-9)
        gt.append(row)
    gt = pd.DataFrame(gt)
    gt["rank_by_mean_score"] = gt.mean_score.rank(ascending=False).astype(int)
    gt = gt.sort_values("rank_by_mean_score")
    tot = gt.drop(columns=["governorate", "rank_by_mean_score"]).sum(numeric_only=True)
    tot["mean_score"], tot["median_score"] = blk.score.mean(), blk.score.median()
    tot["share_of_ranked_in_top_decile"] = tot["top_decile_ha"] / blk.footprint_ha.sum()
    gt = pd.concat([gt, pd.DataFrame([{"governorate": "Strip", **tot.to_dict()}])], ignore_index=True)
    blk["access_jun26_proxy"] = np.where(blk.accessible_jun26_proxy, "accessible (proxy)", "not accessible (proxy)")
    tdt = (blk[blk.top_decile].pivot_table(index="governorate", columns="access_jun26_proxy", values="footprint_ha", aggfunc="sum", fill_value=0))
    tdt["total_ha"] = tdt.sum(axis=1)
    tdt["blocks"] = blk[blk.top_decile].groupby("governorate").size()
    tdt["mean_score"] = blk[blk.top_decile].groupby("governorate").score.mean()
    tdt.loc["Strip"] = tdt.sum()
    tdt.loc["Strip", "mean_score"] = blk[blk.top_decile].score.mean()
    tdt = tdt.reindex([g for g in names if g in tdt.index] + ["Strip"])

    blk.sort_values("rank").to_csv(os.path.join(OUT, "blocks_ranked.csv"), index=False)
    gt.round(3).to_csv(os.path.join(OUT, "ranking_by_governorate.csv"), index=False)
    tdt.round(3).to_csv(os.path.join(OUT, "top_decile_ha.csv"))
    sens.round(4).to_csv(os.path.join(OUT, "sensitivity.csv"), index=False)
    corr = pd.DataFrame(C).corr(method="spearman")
    corr.round(3).to_csv(os.path.join(OUT, "criteria_spearman.csv"))
    desc = pd.DataFrame(C).describe(percentiles=[.05, .25, .5, .75, .95]).T
    desc.round(3).to_csv(os.path.join(OUT, "criteria_summary.csv"))
    meta = {"anchors": P, "weights": WEIGHTS, "imputed_blocks": imputed, "access_thresholds_m": acc_thr,
            "condition_source": cond_path or "proxy (dVV + UNOSAT building points)", "fao_layer": inp["layer"],
            "n_blocks_ranked": int(R.sum()), "ranked_ha": float(area.sum()),
            "strata_ha": {STRATA[k]: float(nfp[st == k].sum() / 100) for k in STRATA},
            "strata_blocks": {STRATA[k]: int((st == k).sum()) for k in STRATA},
            "footprint_ha": float(fp.sum() / 100), "damaged_px_ha": float(dam_px.sum() / 100),
            "access_check_share_beyond_line": {g: float((acc & fp & (inp["gid"] == i)).sum() / (fp & (inp["gid"] == i)).sum())
                                               for i, g in enumerate(names, 1)},
            "accessible_share_of_ranked_area": float(area[blk.accessible_jun26_proxy].sum() / area.sum()),
            "valid_px_share": {k: float(okpx[k].sum() / fp.sum()) for k in okpx},
            "n_points": {"destroyed_severe_buildings_on_grid_px": inp["n_bld_pts"], "greenhouse_px": inp["n_gh_pts"],
                         "osm_water_points": inp["n_water"]}}
    json.dump(meta, open(os.path.join(OUT, "run_meta.json"), "w"), indent=1, default=float)
    plots(sc_b, st, robust_b, sens, names, C, blk)
    print(json.dumps(meta, indent=1, default=float))
    print(gt.round(2).to_string(), "\n", tdt.round(1).to_string(), "\n", sens.round(3).to_string(), "\n", corr.round(2).to_string())


def plots(sc_b, st, robust_b, sens, names, C, blk):
    gov = gpd.read_file(c5.GOV).to_crs(32636)
    ext = (X0, X0 + 10 * W, Y0 - 10 * H, Y0)
    b = gov.total_bounds

    def frame(ax, title):
        gov.boundary.plot(ax=ax, color="k", lw=0.6)
        ax.set_xlim(b[0] - 800, b[2] + 800)
        ax.set_ylim(b[1] - 800, b[3] + 800)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=9)
        x, y = b[0] + 500, b[1] + 500
        ax.plot([x, x + 5000], [y, y], "k", lw=3)
        ax.text(x + 2500, y + 400, "5 km", ha="center", fontsize=8)

    fig, ax = plt.subplots(1, 3, figsize=(16, 8))
    im = ax[0].imshow(np.ma.masked_invalid(sc_b), cmap="viridis", extent=ext, interpolation="nearest")
    fig.colorbar(im, ax=ax[0], shrink=0.6, label="suitability score (0-1)")
    frame(ax[0], "Baseline score, ranked 1 ha blocks")
    cols = ["#ffffff", "#9ecae1", "#e6550d", "#756bb1", "#636363", "#e0e0e0"]
    ax[1].imshow(st, cmap=ListedColormap(cols), vmin=0, vmax=5, extent=ext, interpolation="nearest")
    ax[1].legend(handles=[Patch(fc=cols[k], ec="k", label=STRATA[k]) for k in (1, 2, 3, 4, 5)], loc="upper right", fontsize=7)
    frame(ax[1], "Strata")
    rb = np.ma.masked_less(robust_b.astype(float), 0)
    im = ax[2].imshow(rb, cmap="magma_r", vmin=0, vmax=9, extent=ext, interpolation="nearest")
    fig.colorbar(im, ax=ax[2], shrink=0.6, label="# of 9 weight settings with block in top decile")
    frame(ax[2], "Top-decile robustness (baseline + 8 x +-50% weights)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "maps.png"), dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    s = sens.iloc[::-1]
    colr = ["#3182bd" if k == "weight +-50%" else "#bdbdbd" for k in s.kind]
    ax[0].barh(s.scenario, s.spearman_vs_baseline, color=colr)
    ax[0].set_xlim(min(0.5, s.spearman_vs_baseline.min() - 0.05), 1)
    ax[0].set_title("Spearman rank correlation with baseline (ranked blocks)", fontsize=9)
    ax[1].barh(s.scenario, s.top_decile_retained, color=colr)
    ax[1].set_xlim(0, 1)
    ax[1].set_title("Share of baseline top-decile area still in top decile", fontsize=9)
    for a in ax:
        a.tick_params(labelsize=8)
        a.grid(axis="x", alpha=.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "sensitivity.png"), dpi=130)
    plt.close(fig)

    keys = list(WEIGHTS)
    fig, ax = plt.subplots(1, len(keys), figsize=(14, 3))
    for a, k in zip(ax, keys):
        a.hist(C[k], bins=40, weights=blk.footprint_ha, color="#636363")
        a.set_title(k, fontsize=9)
        a.set_xlabel("criterion score (0-1)", fontsize=8)
    ax[0].set_ylabel("ha (ranked blocks)", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "criteria_hist.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["ee"]:
        download_coef()
    elif a[:1] == ["check"]:
        self_check()
    else:
        main(a[a.index("--condition") + 1] if "--condition" in a else None)
