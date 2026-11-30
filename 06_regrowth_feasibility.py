"""Step 3b feasibility: can vegetation return on damaged cropland during the ceasefire periods of the
current war serve as the outcome variable for a "which damaged land comes back first" model?

Reuses Step 1 (03_damage_baseline.py): the same sample points, the same Sentinel-2 / Cloud Score+ NDVI
series and the same per-pixel harmonic baseline (fit 2017 - Sep 2023, clamped trend). Extends the
series to Nov 2026 and adds point predictors that exist before the October 2025 ceasefire.

Outcome (per pixel, per window):  R = (mean observed NDVI - FLOOR) / (mean expected NDVI - FLOOR),
the share of the pre-war seasonal greenness above bare soil that came back. "Return" = R >= 0.8
(80% of baseline, as in the recovery literature, topic H of references_methods.md).

Stages (each caches to outputs/regrowth/; delete a file to recompute it):
  1. pull NDVI Dec 2025 - Nov 2026 at the Step 1 points, check overlap with the Step 1 series
  2. pull point predictors from Earth Engine (distance to land border, S2 NDBI/BSI, S1 VV/VH)
  3. vector predictors (governorate, FAO-UNOSAT damage, UNOSAT buildings, OSM roads)
  4. per-pixel harmonic analysis -> window ratios, outcomes, departure indices
  5. access strata calibrated to FAO-UNOSAT accessibility shares (no GIS layer of the lines exists)
  6. evidence: weed/cultivation diagnostics, outcome counts, distance/governorate shares, ceasefire 1
  7. first model: logistic regression + random forest, spatial block CV, baselines, importance
Run:  python 06_regrowth_feasibility.py          (self-check only: python 06_regrowth_feasibility.py --check)
"""
import importlib
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
db = importlib.import_module("03_damage_baseline")   # Step 1: s2_daily, design, fit_np, years, CONTROL
from common import ee, GAZA_GEOM

OUT = os.path.join(HERE, "outputs", "regrowth")
DMG = os.path.join(HERE, "outputs", "damage")
DATA = os.path.join(HERE, "data")
os.makedirs(OUT, exist_ok=True)
warnings.filterwarnings("ignore", category=RuntimeWarning)

# ---------------------------------------------------------------- settings
EXT_START, EXT_END = "2025-11-25", "2026-11-14"     # extension of the Step 1 series (overlaps 6 days)
CF1 = ("2025-01-19", "2025-03-18")   # ceasefire 1 in force (OCHA update #257; ended with strikes 18 Mar)
CF2_START = "2025-10-10"             # ceasefire 2 in force; still nominally in force Nov 2026 (OCHA 2026)
FLOOR = 0.12                         # bare-soil NDVI (checked in stage 6: pre-war summer, bare land)
RETURN = 0.80                        # share of expected greenness above FLOOR that counts as "returned"
MIN_EXP = 0.05                       # expected - FLOOR must exceed this for a window to be informative
MIN_OBS = 3
COVERED = 0.08                       # summer NDVI below this = below bare soil (plastic, tents, structures)
THR = json.load(open(os.path.join(DMG, "holdout_summary.json")))["threshold"]   # Step 1: -1.31

# outcome windows (end exclusive)
W = {
    "sp24": ("2024-02-01", "2024-05-01"),    # same season one year earlier, no ceasefire (reference)
    "cf1": ("2025-02-01", "2025-05-01"),     # ceasefire 1 season (Feb-Apr 2025)
    "win26": ("2025-12-01", "2026-05-01"),   # ceasefire 2, winter season 2025-26
    "sum26": ("2026-06-01", "2026-10-01"),   # ceasefire 2, summer 2026 (irrigation needed)
    "aut26": ("2026-10-01", "2026-11-14"),   # ceasefire 2, autumn 2026 (partial)
}
HOLD_W = {"win23": ("2022-12-01", "2023-05-01"), "sum22": ("2022-06-01", "2022-10-01"),
          "sum23": ("2023-06-01", "2023-10-01")}   # no-war windows scored by the 2017-2021 holdout fit
# predictor-condition windows, all before the October 2025 ceasefire
DEP_W = {"autumn2024": ("2024-10-01", "2024-12-01", (10, 11)), "spring2025": ("2025-03-01", "2025-06-01", (3, 5)),
         "summer2025": ("2025-06-01", "2025-10-01", (6, 9))}
TTE = [("2025-10-10", "2025-12-01"), ("2025-12-01", "2026-02-01"), ("2026-02-01", "2026-04-01"),
       ("2026-04-01", "2026-06-01"), ("2026-06-01", "2026-08-01"), ("2026-08-01", "2026-10-01"),
       ("2026-10-01", "2026-11-14")]        # bimonthly windows for the time-to-event variant

# FAO-UNOSAT "Agricultural land ... availability as of 15 October 2025" (FAO CD7340EN): accessible share of
# cropland by governorate = "damaged and accessible" + "not damaged and accessible" bars.
ACCESS_OCT25 = {"North Gaza": 0.16, "Gaza": 0.46, "Deir Al-Balah": 0.75, "Khan Younis": 0.33, "Rafah": 0.12}
ACCESS_OCT25_TOTAL = 0.368
ACCESS_JUN26_TOTAL, ACCESS_JUN26_RAFAH = 0.27, 0.028   # FAO-UNOSAT update as of 24 Jun 2026 (press)
LINE_MARGIN = 300          # m: points this close to a calibrated line are "uncertain" and left out
CF1_BUFFER, CF1_CLEAR = 700, 1000   # Jan 2025 agreement: 700 m buffer in most areas (AP, from the annex)
CRS = "EPSG:32636"
SEED = 0


def out(name):
    return os.path.join(OUT, name)


# ---------------------------------------------------------------- stage 1: NDVI extension
def pull_extension(pts):
    f = out("ndvi_ext_2026.parquet")
    if os.path.exists(f):
        return pd.read_parquet(f)
    parts = []
    for grp, reg in [("gaza", GAZA_GEOM), ("control", db.CONTROL)]:
        sub = pts[(pts.group == "control") == (grp == "control")]
        for a, b in [(EXT_START, "2026-06-01"), ("2026-06-01", EXT_END)]:   # half-years keep requests small
            col = db.s2_daily(reg, a, b)
            dates = col.aggregate_array("date").getInfo()
            stack = col.select("ndvi").toBands().unmask(-9)
            for i in range(0, len(sub), 300):
                chunk = sub.iloc[i:i + 300]
                fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"pid": int(r.pid)})
                                           for r in chunk.itertuples()])
                res = stack.reduceRegions(fc, ee.Reducer.first(), scale=10, crs=CRS, tileScale=4).getInfo()["features"]
                for ft in res:
                    p = ft["properties"]
                    parts.append(pd.DataFrame({"pid": p["pid"], "date": dates,
                                               "ndvi": [p.get(f"{k}_ndvi", -9) for k in range(len(dates))]}))
            print(f"  pulled {grp} {a}..{b} ({len(dates)} dates)", flush=True)
    df = pd.concat(parts)
    df = df[df.ndvi > -2].copy()
    df["date"] = pd.to_datetime(df.date)
    df.to_parquet(f)
    return df


def full_series(pts):
    old = pd.read_parquet(os.path.join(DMG, "sample_ndvi.parquet"))
    new = pull_extension(pts)
    ov = old.merge(new, on=["pid", "date"], suffixes=("_old", "_new"))
    diff = (ov.ndvi_old - ov.ndvi_new).abs()
    print(f"  overlap with Step 1 series: {len(ov)} obs, median |diff| {diff.median():.2e}, max {diff.max():.2e}")
    assert len(ov) == 0 or diff.median() < 1e-3, "extension does not match the Step 1 series"
    ts = pd.concat([old, new[new.date > old.date.max()]]).sort_values(["pid", "date"]).reset_index(drop=True)
    return ts


# ---------------------------------------------------------------- stage 2: EE point predictors
def dist_to_land_border():
    """Same construction as 04_recovery_feasibility.py, at 30 m so the 256-px kernel reaches 7.7 km."""
    proj = ee.Projection(CRS).atScale(30)
    wc = ee.ImageCollection("ESA/WorldCover/v200").first()
    outside = wc.unmask(80).neq(80).And(ee.Image(1).clip(GAZA_GEOM).unmask(0, False).Not())
    return outside.reproject(proj).fastDistanceTransform(256).sqrt().multiply(30).reproject(proj).rename("dist_perim")


def s2_season(a, b, months):
    col = db.s2_daily(GAZA_GEOM, a, b, bands=True).filter(ee.Filter.calendarRange(*months, "month"))
    m = col.select(["B2", "B4", "B8", "B11"]).median()
    ndbi = m.normalizedDifference(["B11", "B8"]).rename("ndbi")
    bsi = m.expression("((s+r)-(n+b))/((s+r)+(n+b))", {"s": m.select("B11"), "r": m.select("B4"),
                                                      "n": m.select("B8"), "b": m.select("B2")}).rename("bsi")
    return ndbi.addBands(bsi)


def s1_season(a, b, months):
    col = (ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(GAZA_GEOM).filterDate(a, b)
           .filter(ee.Filter.eq("instrumentMode", "IW")).filter(ee.Filter.eq("orbitProperties_pass", "DESCENDING"))
           .filter(ee.Filter.eq("relativeOrbitNumber_start", 94))      # one geometry pre and post
           .filter(ee.Filter.calendarRange(*months, "month")).select(["VV", "VH"]))
    return col.map(lambda i: i.focalMedian(15, "square", "meters")).median()


def pull_ee_features(pts):
    f = out("point_features_ee.csv")
    if os.path.exists(f):
        return pd.read_csv(f)
    pre_s2 = s2_season("2022-01-01", "2023-10-01", (6, 9))     # Jun-Sep 2022 + 2023
    post_s2 = s2_season("2025-06-01", "2025-10-01", (6, 9))    # Jun-Sep 2025, just before ceasefire 2
    pre_s1 = s1_season("2022-01-01", "2023-10-01", (6, 9))
    post_s1 = s1_season("2025-06-01", "2025-10-01", (6, 9))
    img = ee.Image.cat([dist_to_land_border(), pre_s2.rename(["ndbi_pre", "bsi_pre"]),
                        post_s2.rename(["ndbi_post", "bsi_post"]), pre_s1.rename(["vv_pre", "vh_pre"]),
                        post_s1.rename(["vv_post", "vh_post"])])
    sub = pts[pts.group != "control"]
    rows = []
    for i in range(0, len(sub), 500):
        fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"pid": int(r.pid)})
                                   for r in sub.iloc[i:i + 500].itertuples()])
        rows += [ft["properties"] for ft in
                 img.reduceRegions(fc, ee.Reducer.first(), scale=10, crs=CRS, tileScale=4).getInfo()["features"]]
        print(f"  EE features {min(i + 500, len(sub))}/{len(sub)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(f, index=False)
    return df


# ---------------------------------------------------------------- stage 3: vector predictors
def fao_layer(release, layer):
    g = os.path.join(DATA, "unosat_cropland", release, "UNOSAT_GazaStrip_Agriculture_DA_GDB_v2.gdb")
    d = gpd.read_file(g, layer=layer)[["Class", "geometry"]]
    return d.set_crs(4326, allow_override=True).to_crs(CRS)


def vector_features(pts):
    f = out("point_features_vec.csv")
    if os.path.exists(f):
        return pd.read_csv(f)
    from sklearn.neighbors import KDTree
    p = gpd.GeoDataFrame(pts[["pid"]], geometry=gpd.points_from_xy(pts.lon, pts.lat), crs=4326).to_crs(CRS)
    df = pd.DataFrame({"pid": p.pid, "x": p.geometry.x, "y": p.geometry.y})
    gov = gpd.read_file(os.path.join(DATA, "boundaries", "gaza_governorates.gpkg"))[["adm2_name", "geometry"]].to_crs(CRS)
    df["gov"] = gpd.sjoin(p, gov, how="left", predicate="within").groupby(level=0).adm2_name.first().values
    for tag, rel, lay in [("fao_dec24", "FAO-PAL-012_UNOSAT_Cropland_DA_GDB_December2024",
                           "Cropland_Damage_NDVI_Gaza_DA_2017_2024_20241230"),
                          ("fao_jul25", "FAO-PAL-015_UNOSAT_Cropland_DA_GDB_July2025",
                           "Cropland_Damage_NDVI_Gaza_DA_2017_2025_20250728")]:
        j = gpd.sjoin(p, fao_layer(rel, lay), how="left", predicate="within").groupby(level=0).Class.first()
        df[tag] = j.map({"Damaged cropland": 1, "Non-affected cropland": 0}).values   # NaN = outside FAO footprint
        print(f"  {tag}: {j.value_counts(dropna=False).to_dict()}", flush=True)
    # UNOSAT building damage sites (destroyed / severe / moderate in any epoch up to 11 Oct 2025)
    cda = os.path.join(DATA, "unosat_cda", "OCHA-CBPF-OPT-031_UNOSAT_Gaza_Strip_CDA_11October2025_GDB",
                       "UNOSAT_GazaStrip_CDA_11October2025.gdb")
    b = gpd.read_file(cda, layer="Damage_Sites_GazaStrip_20251011")
    cls = b[[c for c in b.columns if c.startswith("Main_Damage_Site_Class")]].apply(pd.to_numeric, errors="coerce")
    b = b[cls.where(cls.isin([1, 2, 3])).notna().any(axis=1)].set_crs(4326, allow_override=True).to_crs(CRS)
    tree = KDTree(np.c_[b.geometry.x, b.geometry.y])
    xy = df[["x", "y"]].to_numpy()
    df["dist_bldg"] = tree.query(xy, k=1)[0][:, 0]
    df["n_bldg200"] = tree.query_radius(xy, r=200, count_only=True)
    roads = gpd.read_file(os.path.join(DATA, "osm", "roads.gpkg"), columns=["highway"])
    roads = roads[roads.highway.isin(["primary", "secondary", "tertiary", "primary_link", "secondary_link"])].to_crs(CRS)
    df["dist_road"] = gpd.sjoin_nearest(p, roads[["geometry"]], distance_col="d").groupby(level=0).d.first().values
    df.to_csv(f, index=False)
    return df


# ---------------------------------------------------------------- stage 4: per-pixel analysis
def window_ratio(t_ns, obs, exp, a, b):
    """(n, mean obs, mean expected, R) for window [a, b)."""
    m = (t_ns >= np.datetime64(a)) & (t_ns < np.datetime64(b))
    n = int(m.sum())
    if n < MIN_OBS:
        return n, np.nan, np.nan, np.nan
    mo, me = obs[m].mean(), exp[m].mean()
    return n, mo, me, ((mo - FLOOR) / (me - FLOOR) if me - FLOOR >= MIN_EXP else np.nan)


def classify(r):
    """Outcome classes from window ratios (dict with r_win26, r_sum26, r_aut26, sumgreen). Pure; self-checked."""
    win = r["r_win26"] >= RETURN
    summ = r["r_sum26"] >= RETURN
    aut = r["r_aut26"] >= RETURN
    informative = np.isfinite([r["r_win26"], r["r_sum26"]]).any()
    if not informative:
        return dict(veg_return=np.nan, summer_return=np.nan, persistent=np.nan, cls="not observable")
    any_ret = bool(win or summ)
    cls = "summer return" if summ else ("winter-only return" if win else "no return")
    return dict(veg_return=int(any_ret),
                summer_return=(int(summ) if np.isfinite(r["r_sum26"]) else np.nan),
                persistent=int(bool(win and (summ or aut or r["sumgreen"]))), cls=cls)


def time_to_event(t_ns, obs, exp):
    """First bimonthly window (index) with R >= RETURN after 10 Oct 2025; censored -> (len(TTE), 0)."""
    for k, (a, b) in enumerate(TTE):
        if window_ratio(t_ns, obs, exp, a, b)[3] >= RETURN:
            return k, 1
    return len(TTE), 0


def robust_spread(r):
    if len(r) < 5:
        return np.nan
    q25, q75 = np.percentile(r, [25, 75])
    return (q75 - q25) / 1.349


def analyse_pixel(d, ndvi, sumgreen_thr):
    """d: datetime64 array, ndvi: array. Returns all per-pixel quantities used downstream."""
    t = db.years(pd.Series(d))
    o = {}
    fit = d < np.datetime64(db.FIT_END)
    if fit.sum() < 50:
        return o
    b = db.fit_np(t[fit], ndvi[fit])
    exp = db.design(t) @ b
    resid = ndvi - exp
    months = pd.DatetimeIndex(d).month.to_numpy()
    tt = db.years(pd.Series(pd.date_range("2023-01-01", "2023-12-31", freq="D")))
    curve = db.design(tt) @ b
    mm = pd.date_range("2023-01-01", "2023-12-31", freq="D").month
    o.update(exp_mean=curve.mean(), exp_winter=curve[np.isin(mm, [12, 1, 2, 3, 4])].mean(),
             exp_summer=curve[np.isin(mm, [6, 7, 8, 9])].mean(), amp1=np.hypot(b[2], b[3]),
             amp2=np.hypot(b[4], b[5]), fit_rmse=np.sqrt(np.mean(resid[fit] ** 2)), trend=b[1])
    for k, (a, c, mon) in DEP_W.items():   # Step 1 departure index (same-season robust spread)
        s = robust_spread(resid[fit & (months >= mon[0]) & (months <= mon[1])])
        m = (d >= np.datetime64(a)) & (d < np.datetime64(c))
        o[f"z_{k}"] = resid[m].mean() / s if m.sum() >= MIN_OBS else np.nan
        o[f"d_{k}"] = resid[m].mean() if m.sum() else np.nan
    for k, (a, c) in W.items():
        o[f"n_{k}"], o[f"obs_{k}"], o[f"exp_{k}"], o[f"r_{k}"] = window_ratio(d, ndvi, exp, a, c)
    o["sumgreen"] = bool(o["obs_sum26"] >= sumgreen_thr) if np.isfinite(o["obs_sum26"]) else False
    o.update(classify(o))
    o["tte"], o["event"] = time_to_event(d, ndvi, exp)
    late = d >= np.datetime64("2022-10-01")      # monthly mean residual, for the group curves
    mon = pd.DatetimeIndex(d[late]).strftime("%Y-%m")
    o.update({f"m_{k}": v for k, v in pd.Series(resid[late]).groupby(mon.values).mean().items()})
    # same outcome logic, no-war years, holdout fit (2017-2021) -> how often a normal season "fails"
    hf = d < np.datetime64(db.HOLD_FIT_END)
    bh = db.fit_np(t[hf], ndvi[hf])
    exph = db.design(t, fit_end=db.HOLD_FIT_END) @ bh
    for k, (a, c) in HOLD_W.items():
        o[f"hr_{k}"] = window_ratio(d, ndvi, exph, a, c)[3]
    s = robust_spread((ndvi - exph)[hf & (months >= 3) & (months <= 5)])
    m = (d >= np.datetime64("2022-03-01")) & (d < np.datetime64("2022-06-01"))
    o["hz_spring2022"] = (ndvi - exph)[m].mean() / s if m.sum() >= MIN_OBS else np.nan
    return o


def analyse_all(ts, sumgreen_thr):
    f = out("pixel_table_ts.parquet")
    if os.path.exists(f):
        return pd.read_parquet(f)
    rows = []
    for pid, g in ts.groupby("pid"):
        rows.append({"pid": pid, **analyse_pixel(g.date.to_numpy(), g.ndvi.to_numpy(), sumgreen_thr)})
    df = pd.DataFrame(rows)
    df.to_parquet(f)
    return df


def sumgreen_threshold(ts, pts):
    """Summer greenness that bare/grass land reaches without farming: p95 of pre-war Jun-Sep mean NDVI
    on non-crop Gaza land (WorldCover 30 grass, 60 bare) and the pre-war bare-soil level (p10, for FLOOR)."""
    o = pts[(pts.group == "other") & pts.wc.isin([30, 60])].pid
    s = ts[ts.pid.isin(o) & ts.date.dt.month.isin([6, 7, 8, 9]) & (ts.date < "2023-10-01")]
    per = s.groupby([s.pid, s.date.dt.year]).ndvi.mean()
    return float(per.quantile(.95)), float(per.quantile(.10)), float(per.median())


# ---------------------------------------------------------------- stage 5: access strata
def access_strata(df):
    """Per-governorate distance-to-land-border thresholds so that the share of FAO-footprint cropland points
    beyond the threshold equals FAO-UNOSAT's accessible share (Oct 2025), then one Strip-wide scaling of
    those shares (Rafah fixed at 2.8%) to reach 27% (Jun 2026). Assumes the access line runs roughly
    parallel to the land border within each governorate: that is the proxy and its cost."""
    foot = df[df.fao_jul25.notna() & (df.group == "crop")]
    w = foot.gov.value_counts(normalize=True)

    def thresholds(shares):
        return {g: float(np.quantile(foot[foot.gov == g].dist_perim, 1 - s)) for g, s in shares.items()}

    t_oct = thresholds(ACCESS_OCT25)
    lo, hi = 0.0, 1.0                                   # bisection on the common scale factor
    for _ in range(50):
        k = (lo + hi) / 2
        sh = {g: (ACCESS_JUN26_RAFAH if g == "Rafah" else min(1.0, k * s)) for g, s in ACCESS_OCT25.items()}
        tot = sum(w[g] * sh[g] for g in sh)
        lo, hi = (k, hi) if tot < ACCESS_JUN26_TOTAL else (lo, k)
    t_jun = thresholds(sh)
    cal = pd.DataFrame({"gov": list(ACCESS_OCT25), "share_oct25": list(ACCESS_OCT25.values()),
                        "share_jun26_scaled": [sh[g] for g in ACCESS_OCT25],
                        "dist_thr_oct25_m": [t_oct[g] for g in ACCESS_OCT25],
                        "dist_thr_jun26_m": [t_jun[g] for g in ACCESS_OCT25],
                        "n_fao_points": [int((foot.gov == g).sum()) for g in ACCESS_OCT25]})
    cal["strip_share_check_oct25"] = sum(w[g] * ACCESS_OCT25[g] for g in ACCESS_OCT25)
    cal.to_csv(out("access_calibration.csv"), index=False)
    to = df.gov.map(t_oct)
    tj = df.gov.map(t_jun)
    dd = df.dist_perim
    stratum = np.select([dd > tj + LINE_MARGIN, (dd > to + LINE_MARGIN) & (dd < tj - LINE_MARGIN),
                         dd < to - LINE_MARGIN], ["accessible", "lost access 2026", "not accessible"], "uncertain")
    stratum = np.where(dd.isna() | df.gov.isna(), "unknown", stratum)
    acc0 = np.where(dd > tj, "accessible", np.where(dd > to, "lost access 2026", "not accessible"))
    cf1 = np.select([dd > CF1_CLEAR, dd < CF1_BUFFER], ["outside buffer", "inside buffer"], "uncertain")
    return stratum, acc0, cf1, (dd - to), cal


# ---------------------------------------------------------------- self-check (synthetic series)
def self_check():
    """Outcome logic on synthetic pixels with a known pre-war harmonic (winter crop + small summer crop)."""
    rng = np.random.default_rng(1)
    d = pd.date_range("2017-01-01", "2026-11-13", freq="5D").to_numpy()
    t = db.years(pd.Series(d))
    base = 0.32 + 0.18 * np.cos(2 * np.pi * (t - 0.1)) + 0.06 * np.cos(4 * np.pi * (t - 0.6))
    after = d >= np.datetime64(CF2_START)
    war = (d >= np.datetime64("2023-10-07")) & ~after
    summer = np.isin(pd.DatetimeIndex(d).month, [6, 7, 8, 9])
    winter = np.isin(pd.DatetimeIndex(d).month, [12, 1, 2, 3, 4])
    cases = {
        "recovered": np.where(war, FLOOR, base),                          # crop back after the ceasefire
        "bare": np.where(war | after, FLOOR, base),                       # never comes back
        "weeds": np.where(war, FLOOR, np.where(after & winter, base, np.where(after, FLOOR, base))),
        "late": np.where(war | (after & (d < np.datetime64("2026-11-20"))), FLOOR, base),   # after record end
    }
    res = {k: analyse_pixel(d, v + rng.normal(0, 0.01, len(d)), sumgreen_thr=0.3) for k, v in cases.items()}
    assert res["recovered"]["cls"] == "summer return" and res["recovered"]["veg_return"] == 1, res["recovered"]["cls"]
    assert res["recovered"]["event"] == 1 and res["recovered"]["tte"] <= 1
    assert res["bare"]["cls"] == "no return" and res["bare"]["event"] == 0 and res["bare"]["tte"] == len(TTE)
    assert res["weeds"]["cls"] == "winter-only return" and res["weeds"]["summer_return"] == 0
    assert res["late"]["veg_return"] == 0 and res["late"]["event"] == 0      # right-censored, not a failure
    assert abs(res["recovered"]["r_win26"] - 1) < 0.1 and abs(res["bare"]["r_win26"]) < 0.1
    assert abs(res["bare"]["hr_win23"] - 1) < 0.1          # holdout fit sees an undisturbed 2022-23 season
    print("  self-check passed:", {k: (v["cls"], round(v["r_win26"], 2), round(v["r_sum26"], 2), v["tte"], v["event"])
                                   for k, v in res.items()})


# ---------------------------------------------------------------- assemble the point table
BANDS = [(0, 700), (700, 1500), (1500, 3000), (3000, 5000), (5000, 99999)]
BAND_LABELS = ["0-0.7 km", "0.7-1.5 km", "1.5-3 km", "3-5 km", ">5 km"]


def build_table(pts):
    ts = full_series(pts)
    sg_thr, floor_p10, floor_med = sumgreen_threshold(ts, pts)
    print(f"  non-crop land, pre-war Jun-Sep mean NDVI: p10 {floor_p10:.3f}, median {floor_med:.3f}, "
          f"p95 {sg_thr:.3f} (= summer-greenness threshold)")
    px = analyse_all(ts, sg_thr)
    df = (pts.merge(px, on="pid").merge(vector_features(pts), on="pid", how="left")
          .merge(pull_ee_features(pts), on="pid", how="left"))
    df["tree"] = (df.wc == 10).astype(int)
    for v in ("ndbi", "bsi", "vv", "vh"):
        df[f"d_{v}"] = df[f"{v}_post"] - df[f"{v}_pre"]
    df["log_dist_bldg"] = np.log10(df.dist_bldg + 10)
    zs = df[[f"z_{k}" for k in DEP_W]]
    df["idx_dmg"] = (zs < THR).any(axis=1).astype(int)        # Step 1 index, any window before ceasefire 2
    df["z_min"] = zs.min(axis=1)
    df["fao_dmg"] = (df.fao_jul25 == 1).astype(int)
    df["atrisk"] = ((df.group == "crop") & ((df.idx_dmg == 1) | (df.fao_dmg == 1))).astype(int)
    df["atrisk_cf1"] = ((df.group == "crop") & ((df.z_autumn2024 < THR) | (df.fao_dec24 == 1))).astype(int)
    df["stratum"], df["stratum_nomargin"], df["cf1_access"], df["dist_to_line"], cal = access_strata(df)
    df["band"] = pd.cut(df.dist_perim, [b[0] for b in BANDS] + [BANDS[-1][1]], labels=BAND_LABELS, right=False)
    df["block"] = (df.x // 1000).astype("Int64").astype(str) + "_" + (df.y // 1000).astype("Int64").astype(str)
    from scipy.sparse.csgraph import connected_components
    from sklearn.neighbors import radius_neighbors_graph
    ok = df.x.notna()
    df.loc[ok, "patch"] = connected_components(radius_neighbors_graph(df.loc[ok, ["x", "y"]].to_numpy(), 60))[1]
    df.drop(columns=[c for c in df.columns if c.startswith("m_")]).to_csv(out("pixel_table.csv"), index=False)
    return ts, df, sg_thr, cal


# ---------------------------------------------------------------- stage 6: evidence
def share(s):
    s = s.dropna()
    return pd.Series({"n": len(s), "share": s.mean() if len(s) else np.nan})


def evidence(df):
    crop = df[df.group == "crop"]
    ar = crop[crop.atrisk == 1]
    res = {}
    # (a) outcome rule in no-war years (holdout fit 2017-2021, scored on 2022-23)
    h = {k: float((crop[f"hr_{k}"].dropna() >= RETURN).mean()) for k in HOLD_W}
    h["n_win23"] = int(crop.hr_win23.notna().sum())
    fa = crop[crop.hz_spring2022 < THR]
    h["false_alarm_spring2022_n"] = len(fa)
    h["false_alarm_spring2022_return_win23"] = float((fa.hr_win23.dropna() >= RETURN).mean())
    res["holdout"] = h
    # (b) at-risk definitions
    a = crop.assign(fao=crop.fao_jul25.map({1: "FAO damaged", 0: "FAO not damaged"}).fillna("outside FAO footprint"),
                    idx=np.where(crop.idx_dmg == 1, "index damaged", "index not damaged"))
    pd.crosstab(a.fao, a.idx, margins=True).to_csv(out("atrisk_definitions.csv"))
    rows = []
    for name, m in [("FAO Jul 2025", crop.fao_dmg == 1), ("Step 1 index", crop.idx_dmg == 1),
                    ("union", (crop.fao_dmg == 1) | (crop.idx_dmg == 1)), ("both", (crop.fao_dmg == 1) & (crop.idx_dmg == 1))]:
        for st in ["accessible", "not accessible"]:
            s = crop[m & (crop.stratum == st)]
            rows.append({"at_risk": name, "stratum": st, "n": len(s), "veg_return": s.veg_return.mean(),
                         "summer_return": s.summer_return.mean(), "tree_share": s.tree.mean()})
    pd.DataFrame(rows).round(3).to_csv(out("atrisk_comparison.csv"), index=False)
    # (c) outcome classes by access stratum, with patch and block counts
    rows = []
    for st, g in ar.groupby("stratum"):
        for c, gg in g.groupby("cls"):
            rows.append({"stratum": st, "class": c, "pixels": len(gg), "patches_60m": gg.patch.nunique(),
                         "blocks_1km": gg.block.nunique(), "share_of_stratum": len(gg) / len(g)})
    counts = pd.DataFrame(rows)
    counts.round(3).to_csv(out("outcome_counts.csv"), index=False)
    # (d) candidate outcomes side by side: share per stratum and contrast accessible vs not accessible
    cand = {"R>=0.8 winter 2025-26": ar.r_win26 >= RETURN, "R>=0.8 summer 2026": ar.r_sum26 >= RETURN,
            "summer NDVI >= non-crop p95": ar.sumgreen.astype(bool),
            "any season R>=0.8 (veg_return)": ar.veg_return == 1, "persistent (winter + later)": ar.persistent == 1,
            "event in time-to-event variant": ar.event == 1}
    inform = {"R>=0.8 winter 2025-26": ar.r_win26.notna(), "R>=0.8 summer 2026": ar.r_sum26.notna()}
    rows = []
    for k, v in cand.items():
        m = inform.get(k, pd.Series(True, index=ar.index))
        r = {"outcome": k}
        for st in ["accessible", "lost access 2026", "not accessible"]:
            s = v[m & (ar.stratum == st)]
            r[f"n_{st}"], r[f"share_{st}"] = len(s), s.mean()
        r["contrast_acc_minus_not"] = r["share_accessible"] - r["share_not accessible"]
        rows.append(r)
    pd.DataFrame(rows).round(3).to_csv(out("outcome_candidates.csv"), index=False)
    # (e) comparison groups: same windows on non-crop land and in the control area (weather-year check)
    rows = []
    for name, g in [("cropland at risk, accessible", ar[ar.stratum == "accessible"]),
                    ("cropland at risk, not accessible", ar[ar.stratum == "not accessible"]),
                    ("cropland not at risk", crop[crop.atrisk == 0]),
                    ("non-crop Gaza land (grass/bare), accessible", df[(df.group == "other") & df.wc.isin([30, 60]) & (df.stratum == "accessible")]),
                    ("non-crop Gaza land (grass/bare), all", df[(df.group == "other") & df.wc.isin([30, 60])]),
                    ("control fields (Israel)", df[df.group == "control"])]:
        r = {"group": name, "n": len(g)}
        for k in ["sp24", "cf1", "win26", "sum26", "aut26"]:
            r[f"median_R_{k}"] = g[f"r_{k}"].median()
            r[f"share_R>=0.8_{k}"] = (g[f"r_{k}"].dropna() >= RETURN).mean()
            r[f"median_obs_{k}"] = g[f"obs_{k}"].median()
        # summer NDVI below bare soil: plastic, tents, structures or sealed ground on the field
        r["share_obs_sum26<0.08"] = (g.obs_sum26.dropna() < COVERED).mean()
        r["share_exp_sum26<0.08 (pre-war)"] = (g.exp_sum26.dropna() < COVERED).mean()
        rows.append(r)
    pd.DataFrame(rows).round(3).to_csv(out("comparison_groups.csv"), index=False)
    # (f) matched contrast: accessible vs not, within tree/field x damage-severity tercile
    ar2 = ar[ar.stratum.isin(["accessible", "not accessible"])].copy()
    ar2["sev"] = pd.qcut(ar2.z_min, 3, labels=["severe", "middle", "mild"])
    m = (ar2.groupby(["tree", "sev", "stratum"], observed=True)
         .agg(n=("veg_return", "size"), veg_return=("veg_return", "mean"), summer_return=("summer_return", "mean"),
              sumgreen=("sumgreen", "mean"), r_win26=("r_win26", "median"), r_sum26=("r_sum26", "median")))
    m.round(3).to_csv(out("matched_contrast.csv"))
    # (g) distance bands and governorates (all at-risk; the access test)
    by_band = ar.groupby("band", observed=True).agg(
        n=("veg_return", "size"), veg_return=("veg_return", "mean"), summer_return=("summer_return", "mean"),
        sumgreen=("sumgreen", "mean"), cf1_R08=("r_cf1", lambda s: (s.dropna() >= RETURN).mean()),
        sp24_R08=("r_sp24", lambda s: (s.dropna() >= RETURN).mean()),
        covered_sum26=("obs_sum26", lambda s: (s.dropna() < COVERED).mean()))
    by_band.round(3).to_csv(out("share_by_distance.csv"))
    by_gov = ar.groupby(["gov", "stratum"]).agg(n=("veg_return", "size"), veg_return=("veg_return", "mean"),
                                                summer_return=("summer_return", "mean"), sumgreen=("sumgreen", "mean"))
    by_gov.round(3).to_csv(out("share_by_governorate.csv"))
    # (h) how much does access alone explain? (univariate AUC, no fitting needed)
    from sklearn.metrics import roc_auc_score
    rows = []
    for name, pop in [("all at-risk", ar), ("accessible only", ar[ar.stratum == "accessible"])]:
        for y in ["veg_return", "summer_return", "sumgreen"]:
            p = pop[pop[y].notna() & pop.dist_to_line.notna()]
            yy = p[y].astype(int)
            if yy.nunique() < 2:
                continue
            r = {"population": name, "outcome": y, "n": len(p), "base_rate": yy.mean(),
                 "AUC dist_perim": roc_auc_score(yy, p.dist_perim),
                 "AUC dist_to_line (proxy)": roc_auc_score(yy, p.dist_to_line)}
            if name == "all at-risk":
                acc = p.stratum_nomargin.map({"accessible": 2, "lost access 2026": 1, "not accessible": 0})
                r["AUC access stratum"] = roc_auc_score(yy, acc)
            rows.append(r)
    access = pd.DataFrame(rows).round(3)
    access.to_csv(out("access_test.csv"), index=False)
    # (i) ceasefire 1: inside vs outside the 700 m buffer, Feb-Apr 2025 vs Feb-Apr 2024
    c1 = crop[crop.atrisk_cf1 == 1]
    cf1 = c1.groupby("cf1_access").agg(n=("r_cf1", "size"),
                                       R08_cf1_2025=("r_cf1", lambda s: (s.dropna() >= RETURN).mean()),
                                       R08_sp24=("r_sp24", lambda s: (s.dropna() >= RETURN).mean()),
                                       median_R_cf1=("r_cf1", "median"), median_R_sp24=("r_sp24", "median"))
    cf1.round(3).to_csv(out("ceasefire1_buffer.csv"))
    # (j) time to event (Kaplan-Meier style, bimonthly) by stratum
    km = []
    for st, g in ar[ar.stratum.isin(["accessible", "lost access 2026", "not accessible"])].groupby("stratum"):
        surv, at = 1.0, len(g)
        for k, (a, b) in enumerate(TTE):
            ev = int(((g.tte == k) & (g.event == 1)).sum())
            surv *= 1 - ev / at if at else 1
            km.append({"stratum": st, "window": f"{a}..{b}", "at_risk": at, "events": ev, "share_not_returned": surv})
            at -= ev
    pd.DataFrame(km).round(3).to_csv(out("time_to_event.csv"), index=False)
    # (k) sensitivity of the headline contrast to FLOOR and RETURN, recomputed from stored window means.
    # The 0-0.7 km band is inside every reported restricted zone, so it needs no access proxy.
    rows = []
    for fl in (0.08, 0.10, 0.12, 0.15):
        for rt in (0.7, 0.8, 0.9):
            r = {"floor": fl, "return": rt}
            for k in ("win26", "sum26"):
                rr = (ar[f"obs_{k}"] - fl) / (ar[f"exp_{k}"] - fl)
                rr = rr.where(ar[f"exp_{k}"] - fl >= MIN_EXP)
                ret = (rr >= rt).where(rr.notna())
                for name, m in [("acc", ar.stratum == "accessible"), ("notacc", ar.stratum == "not accessible"),
                                ("band0-0.7", ar.band == "0-0.7 km"), ("band>3", ar.dist_perim >= 3000)]:
                    r[f"{k}_{name}"] = ret[m].mean()
            rows.append(r)
    pd.DataFrame(rows).round(3).to_csv(out("sensitivity_floor_return.csv"), index=False)
    res.update(counts=counts, access=access, by_band=by_band, by_gov=by_gov, cf1=cf1)
    return res


# ---------------------------------------------------------------- stage 7: first model
FEATURES = ["exp_mean", "exp_summer", "amp1", "fit_rmse", "tree", "z_autumn2024", "z_spring2025", "z_summer2025",
            "d_ndbi", "d_bsi", "d_vv", "d_vh", "log_dist_bldg", "n_bldg200", "dist_road", "dist_perim", "fao_dmg"]


def cv_models(d, y, feats, tag, n_splits=5):
    """Grouped K-fold over 1 km blocks. Returns per-fold metrics, permutation importances, LR coefficients."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.inspection import permutation_importance
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score
    from sklearn.model_selection import GroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    govs = [g for g in sorted(d.gov.dropna().unique())][1:]           # one-hot, first level dropped
    gcols = [f"gov_{g}" for g in govs]
    X = d[list(dict.fromkeys(feats + ["dist_perim", "exp_mean"]))].assign(**{c: (d.gov == c[4:]).astype(int) for c in gcols})
    X = X.fillna(X.median())
    yv = d[y].astype(int).to_numpy()
    lr = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, class_weight="balanced"))
    models = {"logistic": (lr, feats + gcols),
              "random forest": (lambda: RandomForestClassifier(500, min_samples_leaf=5, class_weight="balanced",
                                                               n_jobs=-1, random_state=SEED), feats + gcols),
              "baseline: dist_perim only": (lr, ["dist_perim"]),
              "baseline: pre-war productivity only": (lr, ["exp_mean"]),
              "baseline: damage severity only": (lr, ["z_min"]),
              "baseline: governorate only": (lr, gcols)}
    X["z_min"] = d.z_min.fillna(d.z_min.median()).to_numpy()
    skill, imp, coef = [], [], []
    for k, (tr, te) in enumerate(GroupKFold(n_splits).split(X, yv, d.block)):
        if len(np.unique(yv[te])) < 2:
            continue
        for name, (mk, cols) in models.items():
            m = mk().fit(X.iloc[tr][cols], yv[tr])
            p = m.predict_proba(X.iloc[te][cols])[:, 1]
            skill.append({"model": name, "fold": k, "n_test": len(te), "auc": roc_auc_score(yv[te], p),
                          "bal_acc": balanced_accuracy_score(yv[te], p >= 0.5)})
            if name in ("logistic", "random forest"):
                pi = permutation_importance(m, X.iloc[te][cols], yv[te], scoring="roc_auc", n_repeats=10,
                                            random_state=SEED)
                imp += [{"model": name, "fold": k, "feature": c, "importance": v} for c, v in zip(cols, pi.importances_mean)]
            if name == "logistic":
                coef += [{"fold": k, "feature": c, "coef": v} for c, v in zip(cols, m[-1].coef_[0])]
        skill.append({"model": "baseline: majority class", "fold": k, "n_test": len(te), "auc": 0.5, "bal_acc": 0.5})
    skill, imp, coef = pd.DataFrame(skill), pd.DataFrame(imp), pd.DataFrame(coef)
    for t, f in [(skill, "model_skill"), (imp, "importance"), (coef, "coef_folds")]:
        t.assign(population=tag).to_csv(out(f"{f}_{tag}.csv"), index=False)
    return skill, imp, coef


def summarise_model(skill, imp, coef):
    s = skill.groupby("model").agg(auc_mean=("auc", "mean"), auc_sd=("auc", "std"), auc_min=("auc", "min"),
                                   auc_max=("auc", "max"), bal_acc_mean=("bal_acc", "mean"), folds=("auc", "size"))
    i = imp.groupby(["model", "feature"]).importance.agg(["mean", "std", "min", "max"]).reset_index()
    c = coef.groupby("feature").coef.agg(mean="mean", std="std", positive_folds=lambda v: int((v > 0).sum()),
                                         folds="size").reset_index()
    c["sign_stable"] = (c.positive_folds == 0) | (c.positive_folds == c.folds)
    return s.round(3), i, c.round(3)


# ---------------------------------------------------------------- figures
CF_SPANS = [(CF1[0], CF1[1], "ceasefire 1"), (CF2_START, EXT_END, "ceasefire 2")]


def plot_trajectories(ts, df):
    rng = np.random.default_rng(SEED)
    ar = df[(df.atrisk == 1) & df.r_win26.notna()]
    picks = []
    for label, m in [("summer return (accessible)", (ar.stratum == "accessible") & (ar.cls == "summer return")),
                     ("winter-only return (accessible)", (ar.stratum == "accessible") & (ar.cls == "winter-only return")),
                     ("no return (accessible)", (ar.stratum == "accessible") & (ar.cls == "no return")),
                     ("winter-only return (not accessible)", (ar.stratum == "not accessible") & (ar.cls == "winter-only return")),
                     ("no return (not accessible)", (ar.stratum == "not accessible") & (ar.cls == "no return"))]:
        pool = ar[m & (ar.n_win26 >= 10)]
        for pid in pool.pid.sample(min(2, len(pool)), random_state=SEED).tolist():
            picks.append((label, pid))
    ctrl = df[df.group == "control"].pid
    picks.append(("control field (Israel)", int(ctrl.sample(1, random_state=SEED).iloc[0])))
    fig, axes = plt.subplots(len(picks), 1, figsize=(11, 1.9 * len(picks)), sharex=True)
    rows = []
    for ax, (label, pid) in zip(axes, picks):
        g = ts[ts.pid == pid]
        fit = g[g.date < db.FIT_END]
        b = db.fit_np(db.years(fit.date), fit.ndvi.to_numpy())
        tt = pd.Series(pd.date_range("2023-01-01", EXT_END, freq="5D"))
        ax.plot(tt, db.design(db.years(tt)) @ b, color="0.35", lw=1, label="pre-war expectation")
        ax.plot(tt, FLOOR + RETURN * (db.design(db.years(tt)) @ b - FLOOR), color="0.35", lw=.7, ls=":",
                label="80% return line")
        gg = g[g.date >= "2023-01-01"]
        ax.scatter(gg.date, gg.ndvi, s=5, color="tab:green")
        for a, c, _ in CF_SPANS:
            ax.axvspan(pd.Timestamp(a), pd.Timestamp(c), color="tab:blue", alpha=.08, lw=0)
        ax.axvline(pd.Timestamp("2023-10-07"), color="k", ls=":", lw=.8)
        r = df.set_index("pid").loc[pid]
        ax.set_title(f"{label} | pid {pid}, {r.gov}, WC {r.wc}, {r.dist_perim / 1000:.1f} km from land border | "
                     f"R winter26 {r.r_win26:.2f}, summer26 {r.r_sum26:.2f}", fontsize=7.5, loc="left")
        ax.set_ylim(-0.05, 0.9)
        ax.set_ylabel("NDVI", fontsize=7)
        rows.append({"label": label, "pid": pid, **{k: r[k] for k in ["gov", "wc", "lat", "lon", "dist_perim", "stratum",
                                                                     "r_cf1", "r_win26", "r_sum26", "r_aut26", "cls"]}})
    axes[0].legend(fontsize=7, loc="upper left", ncol=2)
    fig.tight_layout()
    fig.savefig(out("trajectories.png"), dpi=120)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(out("trajectories.csv"), index=False)


def plot_group_residuals(df):
    mcols = sorted(c for c in df.columns if c.startswith("m_"))
    groups = {"cropland at risk, accessible": (df.atrisk == 1) & (df.stratum == "accessible"),
              "cropland at risk, not accessible": (df.atrisk == 1) & (df.stratum == "not accessible"),
              "non-crop Gaza land (grass/bare)": (df.group == "other") & df.wc.isin([30, 60]),
              "control fields (Israel)": df.group == "control"}
    tab = pd.DataFrame({k: df.loc[m, mcols].median() for k, m in groups.items()})
    tab.index = pd.to_datetime([c[2:] for c in tab.index]) + pd.Timedelta(days=14)
    tab.to_csv(out("monthly_median_residual.csv"))
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for k in tab:
        ax.plot(tab.index, tab[k], marker=".", lw=1.2, label=f"{k} (n={int(groups[k].sum())})")
    for a, c, lab in CF_SPANS:
        ax.axvspan(pd.Timestamp(a), pd.Timestamp(c), color="tab:blue", alpha=.08, lw=0)
    ax.axhline(0, color="k", lw=.6)
    ax.axvline(pd.Timestamp("2023-10-07"), color="k", ls=":", lw=.8)
    ax.set_ylabel("median NDVI residual\n(observed - pre-war expectation)", fontsize=8)
    ax.set_title("Monthly median departure from each pixel's own pre-war harmonic (shaded: ceasefire periods)", fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out("monthly_residual_by_group.png"), dpi=120)
    plt.close(fig)


def plot_shares(ev):
    fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
    b = ev["by_band"]
    x = np.arange(len(b))
    for i, (c, lab) in enumerate([("sp24_R08", "Feb-Apr 2024 R>=0.8 (no ceasefire)"), ("cf1_R08", "Feb-Apr 2025 R>=0.8 (ceasefire 1)"),
                                  ("veg_return", "veg_return 2025-26 (ceasefire 2)"), ("summer_return", "summer 2026 R>=0.8")]):
        ax[0].bar(x + (i - 1.5) * 0.2, b[c], 0.2, label=lab)
    ax[0].set_xticks(x, [f"{i}\n(n={n})" for i, n in zip(b.index, b.n)], fontsize=7)
    ax[0].set_title("Share of at-risk cropland pixels with vegetation return, by distance to land border", fontsize=8)
    ax[0].legend(fontsize=6.5)
    g = ev["by_gov"].reset_index()
    g = g[g.stratum.isin(["accessible", "lost access 2026", "not accessible"])]
    piv = g.pivot(index="gov", columns="stratum", values="veg_return")
    npiv = g.pivot(index="gov", columns="stratum", values="n")
    x = np.arange(len(piv))
    for i, c in enumerate(piv.columns):
        ax[1].bar(x + (i - 1) * 0.27, piv[c], 0.27, label=c)
        for xi, (v, n) in enumerate(zip(piv[c], npiv[c])):
            if np.isfinite(v):
                ax[1].text(xi + (i - 1) * 0.27, v + .01, f"{int(n)}", ha="center", fontsize=6)
    ax[1].set_xticks(x, piv.index, fontsize=7)
    ax[1].set_title("veg_return (ceasefire 2) by governorate and access stratum (labels: n)", fontsize=8)
    ax[1].legend(fontsize=7)
    for a in ax:
        a.set_ylim(0, 1)
    fig.tight_layout()
    fig.savefig(out("outcome_shares.png"), dpi=120)
    plt.close(fig)


def plot_model(results):
    fig, ax = plt.subplots(1, len(results), figsize=(6 * len(results), 3.8), squeeze=False)
    for a, (tag, (s, _, _)) in zip(ax[0], results.items()):
        s = s.sort_values("auc_mean")
        a.barh(s.index, s.auc_mean, xerr=s.auc_sd, color=["tab:orange" if "baseline" in i else "tab:blue" for i in s.index])
        a.axvline(0.5, color="k", lw=.6)
        a.set_xlim(0.3, 1)
        a.set_title(f"spatial block CV AUC (mean +/- fold SD): {tag}", fontsize=8)
        a.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(out("model_skill.png"), dpi=120)
    plt.close(fig)
    fig, ax = plt.subplots(1, len(results), figsize=(6 * len(results), 5), squeeze=False)
    for a, (tag, (_, i, c)) in zip(ax[0], results.items()):
        rf = i[i.model == "random forest"].set_index("feature").sort_values("mean")
        lr = i[i.model == "logistic"].set_index("feature").reindex(rf.index)
        y = np.arange(len(rf))
        a.barh(y + .2, rf["mean"], .4, xerr=rf["std"], label="random forest")
        a.barh(y - .2, lr["mean"], .4, xerr=lr["std"], label="logistic")
        sg = c.set_index("feature")
        a.set_yticks(y, [f"{f} ({'+' if sg.loc[f, 'mean'] > 0 else '-'}{'' if sg.loc[f, 'sign_stable'] else '?'})"
                         if f in sg.index else f for f in rf.index], fontsize=7)
        a.axvline(0, color="k", lw=.6)
        a.set_title(f"permutation importance (AUC drop), {tag}\nlabel: logistic sign, ? = sign flips across folds", fontsize=8)
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out("importance.png"), dpi=120)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    print("self-check", flush=True)
    self_check()
    pts = pd.read_csv(os.path.join(DMG, "sample_points.csv"))
    print("stages 1-5: series, predictors, per-pixel analysis, access strata", flush=True)
    ts, df, sg_thr, cal = build_table(pts)
    print(cal.round(3).to_string())
    print(df[df.group == "crop"].stratum.value_counts().to_string())
    print("stage 6: evidence", flush=True)
    ev = evidence(df)
    print("holdout:", json.dumps(ev["holdout"], indent=1))
    for f in ["atrisk_definitions", "atrisk_comparison", "outcome_counts", "outcome_candidates", "comparison_groups",
              "matched_contrast", "share_by_distance", "share_by_governorate", "access_test", "ceasefire1_buffer",
              "time_to_event", "sensitivity_floor_return"]:
        print(f"\n== {f}\n" + pd.read_csv(out(f + ".csv")).to_string())
    plot_trajectories(ts, df)
    plot_group_residuals(df)
    plot_shares(ev)
    print("stage 7: models", flush=True)
    ar = df[(df.atrisk == 1)]
    pops = {"accessible_veg_return": (ar[(ar.stratum == "accessible") & ar.veg_return.notna()], "veg_return",
                                      [f for f in FEATURES if f != "dist_perim"] + ["dist_to_line"]),
            "accessible_summer_return": (ar[(ar.stratum == "accessible") & ar.summer_return.notna()], "summer_return",
                                         [f for f in FEATURES if f != "dist_perim"] + ["dist_to_line"]),
            # z_spring2025 / z_summer2025 measure the same greenness a season earlier (a lagged outcome):
            # this variant asks what land condition alone predicts
            "accessible_veg_return_nolag": (ar[(ar.stratum == "accessible") & ar.veg_return.notna()], "veg_return",
                                            [f for f in FEATURES if f not in ("dist_perim", "z_spring2025", "z_summer2025")]
                                            + ["dist_to_line"]),
            "all_strata_veg_return": (ar[ar.stratum.isin(["accessible", "lost access 2026", "not accessible"])
                                         & ar.veg_return.notna()], "veg_return", FEATURES)}
    results = {}
    summary = {}
    for tag, (d, y, feats) in pops.items():
        d = d.reset_index(drop=True)
        print(f"\n== model {tag}: n={len(d)}, base rate {d[y].mean():.3f}, blocks {d.block.nunique()}, "
              f"patches {d.patch.nunique()}", flush=True)
        s, i, c = summarise_model(*cv_models(d, y, feats, tag))
        results[tag] = (s, i, c)
        print(s.to_string())
        print(i[i.model == "random forest"].sort_values("mean", ascending=False).head(8).round(4).to_string())
        print(c.to_string())
        summary[tag] = {"n": len(d), "base_rate": float(d[y].mean()), "blocks": int(d.block.nunique()),
                        "skill": s.reset_index().to_dict("records")}
        i.round(4).to_csv(out(f"importance_summary_{tag}.csv"), index=False)
        c.to_csv(out(f"coef_summary_{tag}.csv"), index=False)
    plot_model({k: results[k] for k in ["accessible_veg_return", "all_strata_veg_return"]})
    json.dump({"holdout": ev["holdout"], "summer_green_threshold": sg_thr, "floor": FLOOR, "threshold_step1": THR,
               "models": summary}, open(out("summary.json"), "w"), indent=1, default=float)
    print("done", flush=True)


if __name__ == "__main__":
    if "--check" in sys.argv:
        self_check()
    else:
        main()
