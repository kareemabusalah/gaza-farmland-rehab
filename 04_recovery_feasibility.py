"""Step 3 feasibility: can 2014 and 2021 Landsat records support a recovery model?

Produces, under outputs/recovery/:
  obs_counts_by_year.csv / .png    clear Landsat obs per cropland pixel per year and sensor
  pre2014_obs.csv                   clear obs per pixel before 8 Jul 2014 (L8 only, L7 only)
  l7_l8_calibration.csv             empirical ETM+ -> OLI NDVI adjustment
  baseline_test.csv                 harmonic (L8-only, L7+L8) vs same-season climatology hindcast
  mask_check.csv                    vegetated-before-2014, built/bare-in-2021 land missing from the mask
  detection.csv                     flagged area per case/window/threshold, conflict vs placebo
  unosat2014_check.csv              flag rate inside UNOSAT 2014 damaged-agriculture polygons vs outside
  distance_profile.csv              flagged share by distance to land border, per window
  units.csv                         flagged pixels, 100 m cells, patches; clustering index
  trajectory_*.csv / trajectories.png  monthly anomaly since conflict, flagged vs unflagged
  thumb_*.png                       anomaly and flag maps

Method (recommended baseline): same-season climatology anomaly, spatially referenced.
  For a season window W and year Y: d = median NDVI in W of Y - mean over reference years of
  the per-year median in W; da = d - median(d over all cropland) removes weather-year shifts;
  z = da / max(sd across reference years, 0.05). Flag: da < -T and z < -2.
"""
import os
import sys
import time
import urllib.request

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ee, GAZA_GEOM

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "recovery")
os.makedirs(OUT, exist_ok=True)

CRS, SCALE = "EPSG:32636", 30
PROJ = ee.Projection(CRS).atScale(SCALE)
REGION = GAZA_GEOM.bounds()
SD_FLOOR = 0.05          # calibration knob: minimum per-pixel interannual SD
THRESHOLDS = [0.10, 0.15, 0.20]
T_MAIN = 0.15
L7_END = "2014-07-08"    # L7 used only before the 2014 conflict (pre-drift, fills the short L8 record)


def rr(img, reducer, mask=None, scale=SCALE):
    if mask is not None:
        img = img.updateMask(mask)
    return img.reduceRegion(reducer, GAZA_GEOM, scale, crs=CRS, maxPixels=1e9, tileScale=4)


# ---------- collections (IDs and scale factors checked against the catalog, Nov 2026) ----------
# Landsat C2 L2 SR: reflectance = DN * 2.75e-05 - 0.2 (REFLECTANCE_MULT/ADD_BAND_x properties).
# QA_PIXEL bits: 0 fill, 1 dilated cloud, 2 cirrus, 3 cloud, 4 cloud shadow.
def _qa_ok(img):
    return img.select("QA_PIXEL").bitwiseAnd(0b11111).eq(0)


def _ndvi(img, red, nir):
    sr = img.select([red, nir]).multiply(2.75e-05).add(-0.2)
    ndvi = sr.normalizedDifference([nir, red]).rename("ndvi")
    ok = _qa_ok(img).And(sr.select(red).gt(0)).And(sr.select(nir).gt(0))
    return ndvi.updateMask(ok).copyProperties(img, ["system:time_start"]).set("sensor", img.get("SPACECRAFT_ID"))


def landsat(cid, red, nir):
    return (ee.ImageCollection(cid).filterBounds(GAZA_GEOM)
            .map(lambda i: ee.Image(_ndvi(i, red, nir))))


L8 = landsat("LANDSAT/LC08/C02/T1_L2", "SR_B4", "SR_B5")
L9 = landsat("LANDSAT/LC09/C02/T1_L2", "SR_B4", "SR_B5")
L7_RAW = landsat("LANDSAT/LE07/C02/T1_L2", "SR_B3", "SR_B4")

wc = ee.ImageCollection("ESA/WorldCover/v200").first().select("Map")
CROP = (wc.remap([10, 40], [1, 1], 0).reduceResolution(ee.Reducer.mean(), maxPixels=64)
        .reproject(PROJ).gte(0.5).clip(GAZA_GEOM))
CROP = CROP.updateMask(CROP)
HA_PER_PX = SCALE * SCALE / 1e4


def safe(c, how):
    """count()/median() of a possibly empty collection; empty -> 0 count or fully masked NDVI."""
    empty = ee.Image.constant(0).rename("ndvi")
    empty = empty if how == "count" else empty.updateMask(0)
    return ee.Image(ee.Algorithms.If(c.size().gt(0), getattr(c, how)(), empty))


def thumb(img, name, vis):
    url = img.clip(GAZA_GEOM).getThumbURL({**vis, "region": REGION, "dimensions": 700, "crs": CRS})
    urllib.request.urlretrieve(url, os.path.join(OUT, f"thumb_{name}.png"))


# ---------- 1. observation counts ----------
def obs_counts():
    rows = []
    for y in range(2010, 2026):
        s, e = f"{y}-01-01", f"{y + 1}-01-01"
        img = ee.Image.cat([
            safe(L7_RAW.filterDate(s, e), "count").rename("L7"),
            safe(L8.filterDate(s, e), "count").rename("L8"),
            safe(L9.filterDate(s, e), "count").rename("L9"),
            safe(L8.merge(L9).filterDate(f"{y}-02-01", f"{y}-05-01"), "count").gte(1).rename("FebApr_cov_L89"),
        ]).unmask(0)
        d = rr(img, ee.Reducer.mean(), CROP).getInfo()
        rows.append({"year": y, **{k: round(v, 2) for k, v in d.items()}})
        print("counts", rows[-1])
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "obs_counts_by_year.csv"), index=False)
    ax = df.plot(x="year", y=["L7", "L8", "L9"], kind="bar", stacked=True, figsize=(9, 4))
    ax.set_ylabel("mean clear obs per cropland pixel")
    ax.set_title("Clear Landsat observations per cropland pixel (QA_PIXEL)")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "obs_counts_by_year.png"), dpi=120); plt.close()

    pct = ee.Reducer.percentile([10, 50, 90])
    pre8 = safe(L8.filterDate("2013-01-01", "2014-07-08"), "count").unmask(0).rename("L8_Apr2013_Jul2014")
    pre7 = safe(L7_RAW.filterDate("2010-07-08", "2014-07-08"), "count").unmask(0).rename("L7_Jul2010_Jul2014")
    d = rr(pre8.addBands(pre7), pct, CROP).getInfo()
    pd.DataFrame([d]).to_csv(os.path.join(OUT, "pre2014_obs.csv"), index=False)
    print("pre-2014 obs percentiles", d)


# ---------- 2. ETM+ -> OLI NDVI calibration (empirical, overlap period) ----------
def calibrate():
    s, e = "2013-04-01", "2014-07-08"
    pair = (L7_RAW.filterDate(s, e).median().rename("l7")
            .addBands(L8.filterDate(s, e).median().rename("l8")))
    pts = pair.updateMask(CROP).sample(GAZA_GEOM, SCALE, PROJ, numPixels=4000, seed=1, geometries=False)
    df = pd.DataFrame([f["properties"] for f in pts.getInfo()["features"]]).dropna()
    b, a = np.polyfit(df.l7, df.l8, 1)
    r = np.corrcoef(df.l7, df.l8)[0, 1]
    res = {"n": len(df), "a": a, "b": b, "r": r, "mean_l7": df.l7.mean(), "mean_l8": df.l8.mean(),
           "rmse_after_adj": float(np.sqrt(np.mean((a + b * df.l7 - df.l8) ** 2)))}
    pd.DataFrame([res]).to_csv(os.path.join(OUT, "l7_l8_calibration.csv"), index=False)
    print("calibration", res)
    return a, b


A, B = calibrate()
L7 = L7_RAW.filterDate("2010-01-01", L7_END).map(
    lambda i: i.multiply(B).add(A).copyProperties(i, ["system:time_start", "sensor"]))
COL = L7.merge(L8).merge(L9)          # L7 only before 8 Jul 2014
L89 = L8.merge(L9)


# ---------- 3. baseline hindcast test ----------
def _harm(img):
    t = ee.Date(img.get("system:time_start")).difference(ee.Date("2014-01-01"), "year")
    w = 2 * np.pi
    x = ee.Image.constant([1]).addBands(ee.Image.constant(t)).addBands(
        ee.Image.constant(t.multiply(w)).cos()).addBands(ee.Image.constant(t.multiply(w)).sin()).addBands(
        ee.Image.constant(t.multiply(2 * w)).cos()).addBands(ee.Image.constant(t.multiply(2 * w)).sin())
    return x.rename(["c", "t", "c1", "s1", "c2", "s2"]).toFloat().addBands(img.select("ndvi")).copyProperties(img, ["system:time_start"])


def baseline_test():
    """Fit on data ending Mar 2014, predict Apr-Jun 2014 (pre-conflict, so truth is known)."""
    test = COL.filterDate("2014-04-01", "2014-07-01").filter(ee.Filter.eq("sensor", "LANDSAT_8")).map(_harm)
    obs_med = test.select("ndvi").median()
    out = {}
    for name, train in [("harmonic_L8only_Apr13-Mar14", L8.filterDate("2013-01-01", "2014-04-01")),
                        ("harmonic_L7L8_Jul10-Mar14", COL.filterDate("2010-07-01", "2014-04-01"))]:
        fit = train.map(_harm).select(["c", "t", "c1", "s1", "c2", "s2", "ndvi"]).reduce(
            ee.Reducer.linearRegression(6, 1))
        coef = fit.select("coefficients").arrayProject([0]).arrayFlatten([["c", "t", "c1", "s1", "c2", "s2"]])
        pred = test.map(lambda i: i.select(["c", "t", "c1", "s1", "c2", "s2"]).multiply(coef)
                        .reduce(ee.Reducer.sum()).rename("p")).median()
        n = train.count().rename("n")
        err = pred.subtract(obs_med).rename("err")
        d = rr(err.abs().rename("abs_err").addBands(coef.select("t").rename("trend")).addBands(n),
               ee.Reducer.percentile([10, 50, 90]), CROP).getInfo()
        d["share_abs_err_gt_0.1"] = rr(err.abs().gt(0.1), ee.Reducer.mean(), CROP).getInfo()["err"]
        out[name] = d
    # climatology: mean of per-year Apr-Jun medians, 2011-2013 (L7 adj + L8)
    clim = ee.ImageCollection([COL.filterDate(f"{y}-04-01", f"{y}-07-01").median() for y in (2011, 2012, 2013)]).mean()
    err = clim.select("ndvi").subtract(obs_med).rename("err")
    d = rr(err.abs().rename("abs_err"), ee.Reducer.percentile([10, 50, 90]), CROP).getInfo()
    d["share_abs_err_gt_0.1"] = rr(err.abs().gt(0.1), ee.Reducer.mean(), CROP).getInfo()["err"]
    out["climatology_AprJun_2011-13"] = d
    # same, after removing the strip-wide shift (spatial reference)
    shift = rr(err, ee.Reducer.median(), CROP).getInfo()["err"]
    err2 = err.subtract(shift)
    d2 = rr(err2.abs().rename("abs_err"), ee.Reducer.percentile([10, 50, 90]), CROP).getInfo()
    d2["share_abs_err_gt_0.1"] = rr(err2.abs().gt(0.1), ee.Reducer.mean(), CROP).getInfo()["err"]
    d2["stripwide_shift"] = shift
    out["climatology_spatialref"] = d2
    df = pd.DataFrame(out).T
    df.to_csv(os.path.join(OUT, "baseline_test.csv"))
    print(df.to_string())


# ---------- 4. mask check: land vegetated pre-2014 that the 2021 mask leaves out ----------
def mask_check():
    pre = COL.filterDate("2010-07-01", "2014-07-01").reduce(ee.Reducer.percentile([90])).rename("p90pre")
    now = L89.filterDate("2020-01-01", "2022-01-01").reduce(ee.Reducer.percentile([90])).rename("p90now")
    built_bare = wc.remap([50, 60], [1, 1], 0).reduceResolution(ee.Reducer.mean(), maxPixels=64).reproject(PROJ).gte(0.5)
    lost = pre.gte(0.4).And(now.lt(0.25)).And(built_bare).clip(GAZA_GEOM)
    in_mask_lost = pre.gte(0.4).And(now.lt(0.25)).And(CROP.unmask(0))
    d = rr(ee.Image.cat([lost.rename("veg2014_builtbare2021_outside_mask"),
                         in_mask_lost.rename("veg2014_bare2021_inside_mask"),
                         CROP.unmask(0).rename("mask_px")]), ee.Reducer.sum(),
           ee.Image(1).clip(GAZA_GEOM)).getInfo()
    d = {k: round(v * HA_PER_PX, 1) for k, v in d.items()}
    pd.DataFrame([d]).to_csv(os.path.join(OUT, "mask_check_ha.csv"), index=False)
    print("mask check (ha)", d)
    thumb(CROP.unmask(0).multiply(0.4).max(lost), "mask_lost_2014_2021", {"min": 0, "max": 1, "palette": ["ffffff", "a0c080", "ff00ff"]})


# ---------- 5. detection: conflict vs placebo ----------
def window_anom(m1, m2, ref_years, post_year, col):
    def med(y):
        return safe(col.filterDate(f"{y}-{m1:02d}-01", ee.Date(f"{y}-{m2:02d}-01").advance(1, "month")), "median")
    refs = ee.ImageCollection([med(y) for y in ref_years])
    ref_mean, ref_sd, ref_n = refs.mean(), refs.reduce(ee.Reducer.stdDev()), refs.count()
    post = med(post_year)
    d = post.subtract(ref_mean).updateMask(ref_n.gte(3)).updateMask(CROP).rename("d")
    shift = rr(d, ee.Reducer.median()).getInfo()["d"]
    da = d.subtract(shift).rename("da")
    z = da.divide(ref_sd.max(SD_FLOOR)).rename("z")
    return da, z, shift


# name, kind, list of (label, m1, m2, ref_years, post_year, collection)
CASES = [
    ("C2014", "conflict", [("SepNov", 9, 11, [2010, 2011, 2012, 2013], 2014, COL),
                           ("FebApr", 2, 4, [2011, 2012, 2013, 2014], 2015, COL)]),
    ("P2019jul", "placebo", [("SepNov", 9, 11, [2015, 2016, 2017, 2018], 2019, L89),
                             ("FebApr", 2, 4, [2016, 2017, 2018, 2019], 2020, L89)]),
    ("P2020jul", "placebo", [("SepNov", 9, 11, [2016, 2017, 2018, 2019], 2020, L89),
                             ("FebApr", 2, 4, [2017, 2018, 2019, 2020], 2021, L89)]),
    ("C2021", "conflict", [("JunAug", 6, 8, [2017, 2018, 2019, 2020], 2021, L89),
                           ("FebApr", 2, 4, [2018, 2019, 2020, 2021], 2022, L89)]),
    ("P2019may", "placebo", [("JunAug", 6, 8, [2015, 2016, 2017, 2018], 2019, L89),
                             ("FebApr", 2, 4, [2016, 2017, 2018, 2019], 2020, L89)]),
    ("P2020may", "placebo", [("JunAug", 6, 8, [2016, 2017, 2018, 2019], 2020, L89),
                             ("FebApr", 2, 4, [2017, 2018, 2019, 2020], 2021, L89)]),
]


def dist_to_land_border():
    # land outside Gaza (WorldCover not water; sea is unmasked to water)
    outside = wc.unmask(80).neq(80).And(ee.Image(1).clip(GAZA_GEOM).unmask(0, False).Not())
    return outside.reproject(PROJ).fastDistanceTransform(256).sqrt().multiply(SCALE).reproject(PROJ).rename("dist")


DIST = dist_to_land_border()
BANDS = [(0, 500), (500, 1500), (1500, 3000), (3000, 99999)]


def immediate_flag(wins):
    """Recommended damage definition: first (immediate post-conflict) window only, T_MAIN."""
    label, m1, m2, refy, posty, col = wins[0]
    da, z, _ = window_anom(m1, m2, refy, posty, col)
    return da.lt(-T_MAIN).And(z.lt(-2)).unmask(0).updateMask(CROP).reproject(PROJ)


def detection(names):
    rows, urows = [], []
    for name, kind, wins in [c for c in CASES if c[0] in names]:
        flag_any = {T: ee.Image(0) for T in THRESHOLDS}
        valid_any = ee.Image(0)
        for label, m1, m2, refy, posty, col in wins:
            da, z, shift = window_anom(m1, m2, refy, posty, col)
            valid = da.mask().reduce(ee.Reducer.min()).gt(0).unmask(0)
            stats = {"case": name, "kind": kind, "window": f"{label}{posty}", "stripwide_shift": round(shift, 4)}
            imgs = [valid.rename("valid")]
            for T in THRESHOLDS:
                f = da.lt(-T).And(z.lt(-2)).unmask(0)
                flag_any[T] = flag_any[T].Or(f)
                imgs.append(f.rename(f"flag_{T*100:.0f}"))
            s = rr(ee.Image.cat(imgs), ee.Reducer.sum(), CROP).getInfo()
            stats["valid_px"] = int(s["valid"])
            for T in THRESHOLDS:
                stats[f"flag_px_{T*100:.0f}"] = int(s[f"flag_{T*100:.0f}"])
                stats[f"flag_pct_{T*100:.0f}"] = round(100 * s[f"flag_{T*100:.0f}"] / max(s["valid"], 1), 2)
            rows.append(stats); print(stats)
            valid_any = valid_any.Or(valid)
            thumb(da, f"{name}_{label}{posty}_da", {"min": -0.3, "max": 0.3,
                                                     "palette": ["8c510a", "d8b365", "f5f5f5", "5ab4ac", "01665e"]})
        s = rr(ee.Image.cat([valid_any.rename("valid")] + [flag_any[T].rename(f"f{T*100:.0f}") for T in THRESHOLDS]),
               ee.Reducer.sum(), CROP).getInfo()
        rows.append({"case": name, "kind": kind, "window": "any", "valid_px": int(s["valid"]),
                     **{f"flag_px_{T*100:.0f}": int(s[f"f{T*100:.0f}"]) for T in THRESHOLDS},
                     **{f"flag_pct_{T*100:.0f}": round(100 * s[f"f{T*100:.0f}"] / max(s["valid"], 1), 2) for T in THRESHOLDS}})
        print(rows[-1])
        # units for the immediate-window flag: pixels, 100 m cells, patches; clustering index
        f = immediate_flag(wins)
        fu = f.unmask(0)
        cell = fu.reduceResolution(ee.Reducer.mean(), maxPixels=64).reproject(ee.Projection(CRS).atScale(100))
        nb = fu.reduceNeighborhood(ee.Reducer.mean(), ee.Kernel.square(1)).multiply(9).subtract(1).divide(8)
        size = fu.selfMask().connectedPixelCount(1024, True)
        # ponytail: patch count = sum of 1/size over patch pixels; exact below 1024 px, undercounts larger patches
        u = rr(ee.Image.cat([ee.Image(1).rename("flag_px"), nb.rename("nb_sum"), size.gte(5).rename("px_in_patches_ge5"),
                             ee.Image(1).divide(size).multiply(size.gte(5)).rename("patches_ge5"),
                             size.gte(1024).rename("px_in_patches_ge1024")]),
               ee.Reducer.sum(), fu.selfMask()).getInfo()
        u.update(rr(cell.gte(0.5).rename("cells100_ge50pct"), ee.Reducer.sum(), None, 100).getInfo())
        base = u["flag_px"] / max(s["valid"], 1)
        u = {"case": name, "kind": kind, "window": wins[0][0] + str(wins[0][4]), **u,
             "flag_ha": round(u["flag_px"] * HA_PER_PX, 1),
             "clustering_index": round(u["nb_sum"] / max(u["flag_px"], 1) / max(base, 1e-9), 2)}
        urows.append(u); print(u)
        thumb(CROP.unmask(0).multiply(0.3).add(fu.multiply(0.7)).clip(GAZA_GEOM), f"{name}_flags",
              {"min": 0, "max": 1, "palette": ["ffffff", "c8d8b0", "d7191c"]})
        for fn, new in (("detection.csv", rows), ("units.csv", urows)):
            path = os.path.join(OUT, fn)
            old = pd.read_csv(path) if os.path.exists(path) else pd.DataFrame(columns=["case"])
            old = old[~old["case"].isin([r["case"] for r in new])]
            pd.concat([old, pd.DataFrame(new)]).to_csv(path, index=False)


def distance_profile():
    """Flagged share (T_MAIN) by distance to the land border, per window, conflict vs placebo."""
    rows = []
    zones = ee.Image.cat([DIST.gte(lo).And(DIST.lt(hi)).rename(f"b{lo}") for lo, hi in BANDS])
    for name, kind, wins in CASES:
        for label, m1, m2, refy, posty, col in wins:
            da, z, _ = window_anom(m1, m2, refy, posty, col)
            f = da.lt(-T_MAIN).And(z.lt(-2)).rename("f")
            for lo, hi in BANDS:
                q = rr(f, ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True),
                       zones.select(f"b{lo}")).getInfo()
                rows.append({"case": name, "kind": kind, "window": f"{label}{posty}", "dist_band_m": f"{lo}-{hi}",
                             "flag_pct": round(100 * (q["f_mean"] or 0), 2), "valid_px": q["f_count"]})
                print(rows[-1])
        pd.DataFrame(rows).to_csv(os.path.join(OUT, "distance_profile.csv"), index=False)


UNOSAT14 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "unosat_2014",
                        "ce20140715pse.shp", "CE20140715PSE.shp")


def _to_ee(path, buffer_m, simplify_m):
    """Dissolve + simplify so the upload fits EE's 10 MB request limit (~1 MB each here)."""
    import geopandas as gpd
    import shapely
    g = gpd.read_file(path).to_crs(32636)
    geom = g.geometry.buffer(buffer_m).union_all().simplify(simplify_m)
    out = gpd.GeoSeries([geom], crs=32636).explode(index_parts=False).to_crs(4326)
    out = gpd.GeoSeries(shapely.set_precision(out.values, 1e-5), crs=4326)
    return ee.FeatureCollection(out.__geo_interface__)


def unosat_check():
    """Independent check against UNOSAT 2014: flag lift inside UNOSAT 'damaged agricultural areas',
    conflict vs placebo windows; and how much of UNOSAT's 7 Jul 2014 cropland the 2021 mask covers."""
    # ponytail: damaged polygons (median 0.03 ha) buffered 15 m, i.e. "within ~half a pixel"
    dmg = _to_ee(os.path.join(UNOSAT14, "Damaged_Agricultural_Areas.shp"), 15, 5)
    veg = _to_ee(os.path.join(UNOSAT14, "Vegetation_L8_20140707.shp"), 0, 15)
    frac = lambda fc: (ee.Image(0).paint(fc, 1).reproject(ee.Projection(CRS).atScale(10))
                       .reduceResolution(ee.Reducer.mean(), maxPixels=16).reproject(PROJ))
    u = frac(dmg).gt(0).rename("u")
    v = frac(veg).gte(0.5).clip(GAZA_GEOM)
    m = rr(ee.Image.cat([v.rename("veg14"), v.And(CROP.unmask(0)).rename("veg14_in_mask"),
                         u.And(CROP.unmask(0)).rename("unosat_in_mask"), u.clip(GAZA_GEOM).rename("unosat_px")]),
           ee.Reducer.sum(), ee.Image(1).clip(GAZA_GEOM)).getInfo()
    rows = [{"case": "mask", **{k: round(x * HA_PER_PX, 1) for k, x in m.items()}}]
    print(rows[0])
    for name, kind, wins in CASES:
        if name not in ("C2014", "P2019jul", "P2020jul"):
            continue
        for label, m1, m2, refy, posty, col in wins:
            da, z, _ = window_anom(m1, m2, refy, posty, col)
            f = da.lt(-T_MAIN).And(z.lt(-2)).rename("f")
            q = f.addBands(u).reduceRegion(ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True)
                                           .group(1, "u"), GAZA_GEOM, SCALE, crs=CRS, maxPixels=1e9, tileScale=4).getInfo()
            g = {x["u"]: x for x in q["groups"]}
            r_in, r_out = g[1]["mean"], g[0]["mean"]
            rows.append({"case": name, "kind": kind, "window": f"{label}{posty}",
                         "flag_pct_in_unosat": round(100 * r_in, 2), "flag_pct_outside": round(100 * r_out, 2),
                         "lift": round(r_in / max(r_out, 1e-9), 2), "px_in_unosat": g[1]["count"],
                         "flagged_px_in_unosat": round(r_in * g[1]["count"])})
            print(rows[-1])
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "unosat2014_check.csv"), index=False)


# ---------- 6. recovery trajectories ----------
def trajectory(name, flag, conflict, ref_start, ref_end, col, k_min, k_max):
    clim = {}
    for m in range(1, 13):
        lo, hi = (m - 2) % 12 + 1, m % 12 + 1
        clim[m] = col.filterDate(ref_start, ref_end).filter(ee.Filter.calendarRange(lo, hi, "month")).median()
    flagged = flag.unmask(0).eq(1)
    res = []
    for k in range(k_min, k_max + 1):
        y, mo = divmod((int(conflict[:4]) * 12 + int(conflict[5:7]) - 1) + k, 12)
        mo += 1
        s = ee.Date.fromYMD(y, mo, 1)
        comp = safe(col.filterDate(s, s.advance(1, "month")), "median")
        a = comp.subtract(clim[mo]).rename("a").updateMask(CROP)
        img = a.addBands(flagged.rename("g").toInt())
        grp = img.reduceRegion(ee.Reducer.median().combine(ee.Reducer.count(), sharedInputs=True)
                               .group(groupField=1, groupName="g"), GAZA_GEOM, SCALE, crs=CRS, maxPixels=1e9, tileScale=4)
        allmed = a.reduceRegion(ee.Reducer.median(), GAZA_GEOM, SCALE, crs=CRS, maxPixels=1e9, tileScale=4).get("a")
        near = a.subtract(ee.Number(ee.Algorithms.If(allmed, allmed, 0))).gt(-0.05).updateMask(flagged)
        nr = near.reduceRegion(ee.Reducer.mean(), GAZA_GEOM, SCALE, crs=CRS, maxPixels=1e9, tileScale=4).get("a")
        d = ee.Dictionary({"groups": grp.get("groups"), "all_median": allmed, "flagged_near_normal": nr})
        for attempt in range(4):  # one month per request: EE caps concurrent aggregations
            try:
                res.append({"k": k, "ym": f"{y}-{mo:02d}", **d.getInfo()})
                break
            except ee.EEException as e:
                if "Too many" not in str(e) or attempt == 3:
                    raise
                time.sleep(30)
        print(name, k, flush=True)
    rows = []
    for p in res:
        r = {"k": p["k"], "ym": p["ym"], "all_median": p.get("all_median"),
             "flagged_share_near_normal": p.get("flagged_near_normal")}
        for g in p.get("groups") or []:
            lab = "flagged" if g["g"] == 1 else "unflagged"
            r[f"{lab}_median"], r[f"{lab}_n"] = g.get("median"), g.get("count")
        rows.append(r)
    df = pd.DataFrame(rows)
    for lab in ("flagged", "unflagged"):
        if f"{lab}_median" in df:
            df[f"{lab}_rel"] = df[f"{lab}_median"] - df["all_median"]
    df.to_csv(os.path.join(OUT, f"trajectory_{name}.csv"), index=False)
    print(df.to_string())
    return df


def trajectories():
    flags = {name: immediate_flag(wins) for name, kind, wins in CASES if name in ("C2014", "C2021", "P2019jul")}
    t14 = trajectory("C2014", flags["C2014"], "2014-07-08", "2010-07-01", "2014-07-01", COL, -12, 48)
    t21 = trajectory("C2021", flags["C2021"], "2021-05-10", "2017-05-01", "2021-05-01", L89, -12, 28)
    tp = trajectory("P2019jul", flags["P2019jul"], "2019-07-08", "2015-07-01", "2019-07-01", L89, -12, 36)
    fig, axs = plt.subplots(3, 1, figsize=(10, 10), sharey=True)
    for ax, (nm, df) in zip(axs, [("2014 conflict (8 Jul 2014)", t14), ("2021 conflict (10 May 2021)", t21),
                                  ("placebo (8 Jul 2019)", tp)]):
        for lab, c in (("flagged", "C3"), ("unflagged", "C0")):
            if f"{lab}_rel" in df:
                ax.plot(df.k, df[f"{lab}_rel"], "o-", ms=3, color=c, label=f"{lab} (median, minus strip-wide median)")
        ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", ls="--", lw=0.8)
        ax.set_title(nm); ax.set_ylabel("NDVI anomaly"); ax.legend(fontsize=8)
    axs[-1].set_xlabel("months since conflict start")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "trajectories.png"), dpi=120); plt.close()


if __name__ == "__main__":
    steps = sys.argv[1:] or ["counts", "baseline", "mask", "detect", "traj", "dist", "unosat"]
    if "counts" in steps:
        obs_counts()
    if "baseline" in steps:
        baseline_test()
    if "mask" in steps:
        mask_check()
    if "detect" in steps:
        detection([a for a in sys.argv[1:] if a in [c[0] for c in CASES]] or [c[0] for c in CASES])
    if "traj" in steps:
        trajectories()
    if "dist" in steps:
        distance_profile()
    if "unosat" in steps:
        unosat_check()
