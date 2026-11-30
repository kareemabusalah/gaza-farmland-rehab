"""Step 1: per-pixel harmonic NDVI baseline (linear regression with feature augmentation)
and a post-war departure index for Gaza cropland.

Model, fitted per pixel by least squares on cloud-masked Sentinel-2 NDVI:
    NDVI(t) = b0 [+ b1*t] + b2 cos(2pi t) + b3 sin(2pi t) + b4 cos(4pi t) + b5 sin(4pi t)
Departure index for a window: mean(observed - expected) / pre-war residual spread.

Stages (each caches to outputs/damage/, delete a file to recompute it):
  1. pull NDVI time series at random sample points (Gaza cropland, other Gaza land, control area)
  2. local numpy analysis on the sample: holdout fit 2017-2021 -> 2022-2023, model/SD variants,
     empirical threshold at a fixed false-alarm rate, sample-pixel plots
  3. self-check: Earth Engine coefficients == numpy least squares at a few pixels
  4. full-resolution Earth Engine run: Strip-wide damaged-area table, z-score thumbnails, GeoTIFFs
Run:  python 03_damage_baseline.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from common import ee, GAZA_GEOM, WAR_START

# ---------------------------------------------------------------- settings
FIT_START = "2017-01-01"
FIT_END = "2023-10-01"            # exclusive; plan: "2017 to Sept 2023"
HOLD_FIT_END = "2022-01-01"       # holdout model: fit 2017-2021 ...
HOLD_END = "2023-10-01"           # ... predict 2022-01-01 .. 2023-09-30
POST_START = WAR_START
POST_END = "2025-12-01"
T0 = "2017-01-01"                 # t = years since T0

CS_MIN = 0.6                      # Cloud Score+ cs_cdf: keep pixels >= this
HARMONICS = 2                     # cos/sin pairs (2 = annual + semi-annual)
TREND = "clamp"                   # b1*t term: "none" | "extrapolate" | "clamp" (fit it, do not extrapolate it); see notes
SD_METHOD = "season_iqr"          # "sd" | "iqr" | "season_iqr" (robust spread of same-season pre-war residuals)
MIN_OBS = 3                       # clear observations needed in a window, else "not observed"
FALSE_ALARM = 0.05                # threshold = this quantile of holdout (no-war) index values
Z_THRESHOLD = None                # None -> derived from the holdout; set a number to override
WC_CLASSES = (40, 10)             # WorldCover cropland + tree cover (orchards) for the Gaza mask

SEASONS = {"spring": (3, 5), "autumn": (10, 11)}
WINDOWS = {
    "spring2024": ("2024-03-01", "2024-06-01"), "autumn2024": ("2024-10-01", "2024-12-01"),
    "spring2025": ("2025-03-01", "2025-06-01"), "autumn2025": ("2025-10-01", "2025-12-01"),
}
HOLD_WINDOWS = {
    "spring2022": ("2022-03-01", "2022-06-01"), "autumn2022": ("2022-10-01", "2022-12-01"),
    "spring2023": ("2023-03-01", "2023-06-01"),
}
# Control: Israeli field crops 8-20 km east of the Gaza fence (no war damage expected on this
# scale, same climate). ponytail: a rectangle, not a buffer of the boundary.
CONTROL = ee.Geometry.Rectangle([34.62, 31.25, 34.80, 31.50])
N_CROP, N_OTHER, N_CONTROL, SEED = 3000, 600, 500, 42
CRS, SCALE = "EPSG:32636", 10

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs", "damage")
os.makedirs(OUT, exist_ok=True)
YEAR_MS = 365.25 * 86400000


# ---------------------------------------------------------------- masks and data
def cropland_mask(region=GAZA_GEOM, classes=WC_CLASSES):
    """1 on cropland, masked elsewhere. Swap this for the Yin et al. / FAO-UNOSAT mask when ready."""
    wc = ee.ImageCollection("ESA/WorldCover/v200").first()
    m = wc.remap(list(classes), [1] * len(classes), 0)
    return m.updateMask(m).clip(region).rename("crop")


def s2_daily(region, start, end, bands=False):
    """Cloud-masked Sentinel-2 L2A, one mosaic per acquisition date, band 'ndvi' (+ reflectance)."""
    cs = ee.ImageCollection("GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED")
    col = (ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED").filterBounds(region).filterDate(start, end)
           .linkCollection(cs, ["cs_cdf"]))

    def prep(img):
        ok = img.select("cs_cdf").gte(CS_MIN)
        out = img.normalizedDifference(["B8", "B4"]).rename("ndvi")
        if bands:
            out = out.addBands(img.select(["B2", "B4", "B8", "B11"]).divide(1e4))
        return out.updateMask(ok).copyProperties(img, ["system:time_start"])

    col = col.map(prep)
    days = col.aggregate_array("system:time_start").map(lambda t: ee.Date(t).format("YYYY-MM-dd")).distinct()

    def mosaic(d):
        d = ee.Date(d)
        return (col.filterDate(d, d.advance(1, "day")).mosaic()
                .set("system:time_start", d.millis(), "date", d.format("YYYY-MM-dd")))

    return ee.ImageCollection(days.map(mosaic))


# ---------------------------------------------------------------- the model (EE and numpy twins)
def xnames(trend=TREND):
    n = ["const"] + (["t"] if trend != "none" else [])
    for k in range(1, HARMONICS + 1):
        n += [f"cos{k}", f"sin{k}"]
    return n


def t_years(date):
    return (pd.Timestamp(date) - pd.Timestamp(T0)).total_seconds() * 1000 / YEAR_MS


def design(t, trend=TREND, fit_end=FIT_END):
    """Feature augmentation: [1, t, cos 2pi t, sin 2pi t, cos 4pi t, sin 4pi t].
    trend="clamp": the t column is capped at the end of the fit window, so the fitted trend sets the
    level at the end of the pre-war period but is not extrapolated into 2024-25 (no effect on the fit
    itself, where every t is before fit_end)."""
    tt = np.minimum(t, t_years(fit_end)) if trend == "clamp" else t
    cols = [np.ones_like(t)] + ([tt] if trend != "none" else [])
    for k in range(1, HARMONICS + 1):
        cols += [np.cos(2 * np.pi * k * t), np.sin(2 * np.pi * k * t)]
    return np.column_stack(cols)


def add_x(img, trend=TREND, fit_end=FIT_END):
    """Earth Engine twin of design(): one band per feature, plus 'ndvi'."""
    t = ee.Image.constant(ee.Number(img.get("system:time_start")).subtract(ee.Date(T0).millis()).divide(YEAR_MS))
    tt = t.min(t_years(fit_end)) if trend == "clamp" else t
    bands = [ee.Image.constant(1)] + ([tt] if trend != "none" else [])
    for k in range(1, HARMONICS + 1):
        a = t.multiply(2 * np.pi * k)
        bands += [a.cos(), a.sin()]
    return ee.Image(ee.Image.cat(bands).rename(xnames(trend)).float().addBands(img.select("ndvi")).copyProperties(
        img, ["system:time_start"]))


def fit_ee(col, trend=TREND):
    """ee.Reducer.linearRegression -> 'coefficients' array (numX x 1); flattened to one band per term."""
    n = len(xnames(trend))
    reg = col.map(lambda i: add_x(i, trend, POST_END)).select(xnames(trend) + ["ndvi"]).reduce(
        ee.Reducer.linearRegression(n, 1))
    return reg.select("coefficients").arrayProject([0]).arrayFlatten([xnames(trend)])


def resid_ee(col, coef, trend=TREND, fit_end=FIT_END):
    def f(i):
        x = add_x(i, trend, fit_end)
        pred = x.select(xnames(trend)).multiply(coef).reduce(ee.Reducer.sum())
        return x.select("ndvi").subtract(pred).rename("r").copyProperties(i, ["system:time_start"])
    return col.map(f)


def spread_ee(r, method=SD_METHOD, season=None):
    if method == "sd":
        return r.reduce(ee.Reducer.stdDev()).rename("s")
    if method == "season_iqr":
        r = r.filter(ee.Filter.calendarRange(*SEASONS[season], "month"))
    q = r.reduce(ee.Reducer.percentile([25, 75]))
    return q.select("r_p75").subtract(q.select("r_p25")).divide(1.349).rename("s")


def zscores_ee(region, fit_end, windows, trend=TREND, method=SD_METHOD):
    """Bands z_<window> (departure index), n_<window> (clear obs), d_<window> (mean residual) + coefficients."""
    fitcol = s2_daily(region, FIT_START, fit_end)
    coef = fit_ee(fitcol, trend)
    rfit = resid_ee(fitcol, coef, trend, fit_end)
    post = s2_daily(region, min(w[0] for w in windows.values()), max(w[1] for w in windows.values()))
    rpost = resid_ee(post, coef, trend, fit_end)
    out = [coef]
    for name, (a, b) in windows.items():
        season = "spring" if name.startswith("spring") else "autumn"
        w = rpost.filterDate(a, b)
        s = spread_ee(rfit, method, season)
        out += [w.mean().divide(s).rename(f"z_{name}"), w.count().rename(f"n_{name}"), w.mean().rename(f"d_{name}")]
    return ee.Image.cat(out)


def fit_np(t, y, trend=TREND):
    X = design(t, trend, POST_END)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return b


def spread_np(r, months, method, season):
    if method == "sd":
        return np.std(r, ddof=1)
    if method == "season_iqr":
        lo, hi = SEASONS[season]
        r = r[(months >= lo) & (months <= hi)]
    if len(r) < 5:
        return np.nan
    p25, p75 = np.percentile(r, [25, 75])
    return (p75 - p25) / 1.349


# ---------------------------------------------------------------- stage 1: sample time series
def make_points():
    pts_file = os.path.join(OUT, "sample_points.csv")
    if os.path.exists(pts_file):
        return pd.read_csv(pts_file)
    wc = ee.ImageCollection("ESA/WorldCover/v200").first().rename("wc")
    crop = wc.updateMask(cropland_mask())
    other = wc.updateMask(wc.remap([20, 30, 50, 60], [1] * 4, 0)).clip(GAZA_GEOM)
    ctrl = wc.updateMask(wc.eq(40)).clip(CONTROL)
    rows = []
    for grp, img, reg, n in [("crop", crop, GAZA_GEOM, N_CROP), ("other", other, GAZA_GEOM, N_OTHER),
                             ("control", ctrl, CONTROL, N_CONTROL)]:
        fc = img.sample(region=reg, scale=SCALE, projection=CRS, numPixels=n * 3, seed=SEED,
                        geometries=True).limit(n)
        for f in fc.getInfo()["features"]:
            lon, lat = f["geometry"]["coordinates"]
            rows.append((grp, f["properties"]["wc"], lon, lat))
    df = pd.DataFrame(rows, columns=["group", "wc", "lon", "lat"])
    df.insert(0, "pid", range(len(df)))
    df.to_csv(pts_file, index=False)
    return df


def pull_series(pts):
    f = os.path.join(OUT, "sample_ndvi.parquet")
    if os.path.exists(f):
        return pd.read_parquet(f)
    parts = []
    for grp, reg in [("gaza", GAZA_GEOM), ("control", CONTROL)]:
        sub = pts[(pts.group == "control") == (grp == "control")]
        for year in range(int(FIT_START[:4]), int(POST_END[:4]) + 1):
            # ponytail: one year x 300 points per request keeps under the interactive memory limit
            col = s2_daily(reg, f"{year}-01-01", min(f"{year + 1}-01-01", POST_END))
            dates = col.aggregate_array("date").getInfo()
            stack = col.select("ndvi").toBands().unmask(-9)
            for i in range(0, len(sub), 300):
                chunk = sub.iloc[i:i + 300]
                fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"pid": int(r.pid)})
                                           for r in chunk.itertuples()])
                res = stack.reduceRegions(fc, ee.Reducer.first(), scale=SCALE, crs=CRS,
                                          tileScale=4).getInfo()["features"]
                for ft in res:
                    p = ft["properties"]
                    vals = [p.get(f"{k}_ndvi", -9) for k in range(len(dates))]
                    parts.append(pd.DataFrame({"pid": p["pid"], "date": dates, "ndvi": vals}))
            print(f"  pulled {grp} {year} ({len(dates)} dates)", flush=True)
    df = pd.concat(parts)
    df = df[df.ndvi > -2].copy()
    df["date"] = pd.to_datetime(df.date)
    df.to_parquet(f)
    return df


def pull_spectra(pts):
    """2022 median reflectance at the Gaza points (used only to find greenhouse-like pixels)."""
    f = os.path.join(OUT, "sample_spectra.csv")
    if os.path.exists(f):
        return pd.read_csv(f)
    med = s2_daily(GAZA_GEOM, "2022-01-01", "2023-01-01", bands=True).median()
    sub = pts[pts.group != "control"]
    rows = []
    for i in range(0, len(sub), 1000):
        fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"pid": int(r.pid)})
                                   for r in sub.iloc[i:i + 1000].itertuples()])
        rows += [ft["properties"] for ft in
                 med.reduceRegions(fc, ee.Reducer.first(), scale=SCALE, crs=CRS).getInfo()["features"]]
    df = pd.DataFrame(rows)
    df.to_csv(f, index=False)
    return df


# ---------------------------------------------------------------- stage 2: local analysis
def years(d):
    return ((d - pd.Timestamp(T0)).dt.total_seconds() * 1000 / YEAR_MS).to_numpy()


def analyse_pixel(g, fit_end, windows, trend, method):
    """Fit one pixel, return dict of z/n per window plus fit diagnostics."""
    fit = g[(g.date >= FIT_START) & (g.date < fit_end)]
    out = {"n_fit": len(fit)}
    if len(fit) < 20:
        return out
    t = years(fit.date)
    b = fit_np(t, fit.ndvi.to_numpy(), trend)
    r = fit.ndvi.to_numpy() - design(t, trend, fit_end) @ b
    m = fit.date.dt.month.to_numpy()
    out.update(sd=np.std(r, ddof=1), iqr=spread_np(r, m, "iqr", None),
               s_spring=spread_np(r, m, "season_iqr", "spring"), s_autumn=spread_np(r, m, "season_iqr", "autumn"),
               mean_ndvi=fit.ndvi.mean(), amp=np.hypot(*b[-2 * HARMONICS:][:2]))
    for name, (a, c) in windows.items():
        w = g[(g.date >= a) & (g.date < c)]
        season = "spring" if name.startswith("spring") else "autumn"
        s = spread_np(r, m, method, season)
        rw = w.ndvi.to_numpy() - design(years(w.date), trend, fit_end) @ b
        out[f"n_{name}"] = len(w)
        out[f"z_{name}"] = rw.mean() / s if len(w) >= MIN_OBS else np.nan
        out[f"d_{name}"] = rw.mean() if len(w) else np.nan
    if fit_end == HOLD_FIT_END:
        h = g[(g.date >= HOLD_FIT_END) & (g.date < HOLD_END)]
        rh = h.ndvi.to_numpy() - design(years(h.date), trend, fit_end) @ b
        out.update(n_hold=len(h), rmse=np.sqrt(np.mean(rh ** 2)) if len(h) else np.nan,
                   bias=rh.mean() if len(h) else np.nan, rmse_fit=np.sqrt(np.mean(r ** 2)))
    return out


def run_variants(ts, pts):
    f = os.path.join(OUT, "sample_variants.parquet")
    if os.path.exists(f):
        return pd.read_parquet(f)
    rows = []
    groups = dict(tuple(ts.groupby("pid")))
    for trend in ("none", "extrapolate", "clamp"):
        for method in ("sd", "iqr", "season_iqr"):
            for pid, g in groups.items():
                h = analyse_pixel(g, HOLD_FIT_END, HOLD_WINDOWS, trend, method)
                p = analyse_pixel(g, FIT_END, WINDOWS, trend, method)
                rows.append({"pid": pid, "trend": trend, "method": method,
                             **{f"h_{k}": v for k, v in h.items()}, **{f"p_{k}": v for k, v in p.items()}})
            print(f"  variant trend={trend} method={method} done", flush=True)
    df = pd.DataFrame(rows).merge(pts, on="pid")
    df.to_parquet(f)
    return df


def threshold_for(v, far=FALSE_ALARM):
    z = v[[f"h_z_{w}" for w in HOLD_WINDOWS]].to_numpy().ravel()
    z = z[np.isfinite(z)]
    return float(np.quantile(z, far)), z


def summarise(var, ts):
    crop = var[var.group == "crop"]
    ctrl = var[var.group == "control"]
    rows = []
    for (trend, method), v in crop.groupby(["trend", "method"]):
        thr, z = threshold_for(v)
        c = ctrl[(ctrl.trend == trend) & (ctrl.method == method)]
        row = {"trend": trend, "method": method, "threshold": round(thr, 2),
               "far_at_-2": round(np.mean(z < -2), 3),
               "holdout_rmse_median": round(v.h_rmse.median(), 3), "holdout_bias_median": round(v.h_bias.median(), 3),
               "holdout_bias_p05": round(v.h_bias.quantile(.05), 3), "holdout_bias_p95": round(v.h_bias.quantile(.95), 3),
               "holdout_abs_bias_gt_0.1": round(np.mean(v.h_bias.abs() > .1), 3)}
        for w in HOLD_WINDOWS:
            row[f"far_{w}"] = round(np.mean(v[f"h_z_{w}"].dropna() < thr), 3)
            row[f"ctrl_far_{w}"] = round(np.mean(c[f"h_z_{w}"].dropna() < thr), 3)
        for w in WINDOWS:
            zz = v[f"p_z_{w}"].dropna()
            row[f"dmg_{w}"] = round(np.mean(zz < thr), 3)
            row[f"ctrl_{w}"] = round(np.mean(c[f"p_z_{w}"].dropna() < thr), 3)
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(OUT, "variants_summary.csv"), index=False)
    return s


def obs_per_year(ts, pts):
    d = ts.merge(pts[["pid", "group"]], on="pid")
    d["year"] = d.date.dt.year
    c = d.groupby(["group", "pid", "year"]).size().unstack(fill_value=0)
    q = c.groupby(level="group").quantile([.1, .5, .9]).round(0)
    q.to_csv(os.path.join(OUT, "clear_obs_per_pixel_year.csv"))
    return q


def heteroscedasticity(var):
    v = var[(var.group == "crop") & (var.trend == TREND) & (var.method == "iqr")]
    ratio = (v.p_s_spring / v.p_s_autumn).dropna()
    return {"median_spring_spread": float(v.p_s_spring.median()), "median_autumn_spread": float(v.p_s_autumn.median()),
            "median_all_months_iqr_spread": float(v.p_iqr.median()), "median_sd": float(v.p_sd.median()),
            "median_ratio_spring_over_autumn": float(ratio.median()),
            "share_ratio_gt_1.5_or_lt_0.67": float(np.mean((ratio > 1.5) | (ratio < 1 / 1.5))),
            "median_sd_over_iqr_spread": float((v.p_sd / v.p_iqr).median())}


# ---------------------------------------------------------------- sample-pixel plots
def pick_pixels(var, spec):
    v = var[(var.trend == TREND) & (var.method == SD_METHOD)].merge(spec, on="pid", how="left")
    v = v[v.p_n_fit > 100]
    picks = {}
    crop40 = v[(v.group == "crop") & (v.wc == 40)]
    fc = crop40[crop40.p_iqr < crop40.p_iqr.quantile(.5)].sort_values("p_amp", ascending=False)
    picks["field crop A"], picks["field crop B"] = fc.pid.iloc[0], fc.pid.iloc[len(fc) // 10]
    orch = v[(v.group == "crop") & (v.wc == 10) & (v.p_mean_ndvi > .45)].sort_values("p_amp")
    picks["orchard A"], picks["orchard B"] = orch.pid.iloc[0], orch.pid.iloc[len(orch) // 10]
    picks["rotating / unstable field"] = crop40.sort_values("p_iqr").pid.iloc[-len(crop40) // 50]
    # greenhouse-like: very bright, flat visible-NIR spectrum (white plastic), low NDVI. On 10 m RGB chips
    # the top pick (pid 1224) is a white block inside fields; the second is ambiguous (could be roofs).
    gh = v[(v.group != "control") & (v.p_mean_ndvi < .3) & (v.B2 > .12)].copy()
    gh["score"] = gh.B2 - gh.B11 / 3
    gh = gh.sort_values("score", ascending=False)
    picks["greenhouse-like A"], picks["greenhouse-like B (unconfirmed)"] = gh.pid.iloc[0], gh.pid.iloc[1]
    picks["control (Israel field)"] = v[v.group == "control"].sort_values("p_amp", ascending=False).pid.iloc[5]
    return picks


def plot_pixels(ts, var, picks, pts):
    rows = []
    fig, axes = plt.subplots(len(picks), 1, figsize=(12, 2.3 * len(picks)), sharex=True)
    for ax, (label, pid) in zip(axes, picks.items()):
        g = ts[ts.pid == pid]
        fit = g[(g.date >= FIT_START) & (g.date < FIT_END)]
        b = fit_np(years(fit.date), fit.ndvi.to_numpy())
        tt = pd.Series(pd.date_range(FIT_START, POST_END, freq="5D"))
        ax.plot(tt, design(years(tt)) @ b, color="0.3", lw=1, label="expected (pre-war fit)")
        pre = g.date < FIT_END
        ax.scatter(g.date[pre], g.ndvi[pre], s=5, color="tab:blue", label="observed pre-war")
        ax.scatter(g.date[~pre], g.ndvi[~pre], s=5, color="tab:red", label="observed post-war")
        ax.axvline(pd.Timestamp(WAR_START), color="k", ls=":", lw=1)
        for a, c in WINDOWS.values():
            ax.axvspan(pd.Timestamp(a), pd.Timestamp(c), color="orange", alpha=.15, lw=0)
        p = pts.set_index("pid").loc[pid]
        r = var[(var.pid == pid) & (var.trend == TREND) & (var.method == SD_METHOD)].iloc[0]
        zs = " ".join(f"{w[:2]}{w[-2:]}:{r[f'p_z_{w}']:.1f}" for w in WINDOWS)
        ax.set_title(f"{label}  pid {pid} ({p.lat:.4f}N {p.lon:.4f}E, WC {p.wc})  z: {zs}", fontsize=8, loc="left")
        ax.set_ylim(-0.1, 0.95)
        ax.set_ylabel("NDVI", fontsize=8)
        rows.append({"label": label, "pid": pid, "lat": p.lat, "lon": p.lon, "wc": p.wc,
                     **{k: r[k] for k in r.index if k.startswith("p_") and not k.startswith("p_d_")}})
    axes[0].legend(fontsize=7, ncol=3, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "sample_pixel_fits.png"), dpi=120)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "sample_pixels.csv"), index=False)


def plot_holdout(var, thr):
    v = var[(var.group == "crop") & (var.trend == TREND) & (var.method == SD_METHOD)]
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.5))
    ax[0].hist(v.h_rmse.dropna(), 60, color="tab:blue")
    ax[0].set_title("holdout RMSE per pixel (2022 - Sep 2023)", fontsize=9)
    ax[1].hist(v.h_bias.dropna().clip(-.4, .4), 60, color="tab:blue")
    ax[1].set_title("holdout bias per pixel (obs - expected)", fontsize=9)
    _, zh = threshold_for(v)
    bins = np.linspace(-8, 6, 80)
    ax[2].hist(zh.clip(-8, 6), bins, density=True, alpha=.6, label="holdout seasons 2022-23 (no war)")
    zp = v[[f"p_z_{w}" for w in WINDOWS]].to_numpy().ravel()
    ax[2].hist(zp[np.isfinite(zp)].clip(-8, 6), bins, density=True, alpha=.6, label="post-war windows 2024-25")
    ax[2].axvline(thr, color="k", ls="--", label=f"threshold {thr:.2f} ({FALSE_ALARM:.0%} false alarm)")
    ax[2].legend(fontsize=7)
    ax[2].set_title("departure index distribution, cropland sample", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "holdout_summary.png"), dpi=120)
    plt.close(fig)


# ---------------------------------------------------------------- stage 3: self-check
def self_check(ts, pts, n=3):
    """EE linearRegression coefficients must equal numpy lstsq on the same pixel series."""
    crop = pts[pts.group == "crop"].iloc[:n]
    coef = fit_ee(s2_daily(GAZA_GEOM, FIT_START, FIT_END))
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"pid": int(r.pid)})
                               for r in crop.itertuples()])
    res = coef.reduceRegions(fc, ee.Reducer.first(), scale=SCALE, crs=CRS).getInfo()["features"]
    worst = 0
    for ft in res:
        p = ft["properties"]
        g = ts[(ts.pid == p["pid"]) & (ts.date < FIT_END)]
        b_np = fit_np(years(g.date), g.ndvi.to_numpy())
        b_ee = np.array([p[k] for k in xnames()])
        worst = max(worst, np.abs(b_np - b_ee).max())
        print(f"  pid {p['pid']}: ee {np.round(b_ee, 4)}  np {np.round(b_np, 4)}")
    assert worst < 1e-3, f"EE and numpy coefficients differ by {worst}"
    print(f"  self-check passed (max |diff| = {worst:.2e})")
    return worst


# ---------------------------------------------------------------- stage 4: full-resolution EE
def area_table(thr, trend=TREND, method=SD_METHOD, tag=""):
    """Strip-wide damaged hectares per window at full 10 m resolution (one request per window)."""
    f = os.path.join(OUT, f"damaged_area_strip{tag}.csv")
    if os.path.exists(f):
        return pd.read_csv(f)
    ha = ee.Image.pixelArea().divide(1e4)
    rows = []
    for w, span in WINDOWS.items():
        z = zscores_ee(GAZA_GEOM, FIT_END, {w: span}, trend, method)
        ok = z.select(f"n_{w}").gte(MIN_OBS)
        bands = [ha.rename("crop"), ha.updateMask(ok).rename("obs"),
                 ha.updateMask(ok.And(z.select(f"d_{w}").lt(-0.1))).rename("drop01")]
        cuts = [("thr", thr), ("m1", -1.0), ("m2", -2.0), ("m3", -3.0)]
        bands += [ha.updateMask(ok.And(z.select(f"z_{w}").lt(t))).rename(n) for n, t in cuts]
        s = ee.Image.cat(bands).updateMask(cropland_mask()).reduceRegion(
            ee.Reducer.sum(), GAZA_GEOM, SCALE, crs=CRS, maxPixels=1e10, tileScale=4).getInfo()
        row = {"window": w, "cropland_ha": s["crop"], "observed_ha": s["obs"]}
        for n, lab in [("thr", f"z<{thr:.2f}"), ("m1", "z<-1"), ("m2", "z<-2"), ("m3", "z<-3"),
                       ("drop01", "mean residual<-0.1")]:
            row[f"ha {lab}"] = s[n]
            row[f"% {lab}"] = 100 * s[n] / s["obs"]
        rows.append(row)
        print(f"  area {w}: {row}", flush=True)
    df = pd.DataFrame(rows).round(1)
    df.to_csv(f, index=False)
    return df


def thumbnails(thr):
    import urllib.error
    import urllib.request
    region = GAZA_GEOM.bounds()
    pal = ["67001f", "b2182b", "d6604d", "f4a582", "fddbc7", "f7f7f7", "d1e5f0", "92c5de", "4393c3", "2166ac"]
    for w, span in WINDOWS.items():
        # one window per request: the four-window image exceeds the thumbnail compute limit
        zimg = zscores_ee(GAZA_GEOM, FIT_END, {w: span}).updateMask(cropland_mask())
        z = zimg.select(f"z_{w}").updateMask(zimg.select(f"n_{w}").gte(MIN_OBS))
        bg = ee.Image(0.85).visualize(min=0, max=1, palette=["000000", "ffffff"]).clip(GAZA_GEOM)
        vis = bg.blend(z.visualize(min=-6, max=4, palette=pal))
        for dim in (900, 600, 400):  # thumbnails time out now and then; retry smaller
            try:
                url = vis.getThumbURL({"region": region, "dimensions": dim, "format": "png", "crs": CRS})
                urllib.request.urlretrieve(url, os.path.join(OUT, f"zmap_{w}.png"))
                print(f"  thumbnail {w} ({dim} px)", flush=True)
                break
            except urllib.error.HTTPError as e:
                print(f"  thumbnail {w} at {dim} px failed: {e.read()[:200]}", flush=True)
    with open(os.path.join(OUT, "zmap_legend.txt"), "w") as fh:
        fh.write(f"z colour scale -6 (dark red) .. 0 (white) .. +4 (blue); grey = Strip outside cropland "
                 f"mask or < {MIN_OBS} clear obs. Threshold for 'damaged' = {thr:.2f}.\n")


def export_geotiffs(start_tasks=False):
    """Full-res z rasters (int16, z*100). Uses Drive export tasks; not started unless asked."""
    zimg = zscores_ee(GAZA_GEOM, FIT_END, WINDOWS).updateMask(cropland_mask())
    zb = zimg.select([f"z_{w}" for w in WINDOWS]).multiply(100).round().toInt16()
    nb = zimg.select([f"n_{w}" for w in WINDOWS]).toInt16()
    task = ee.batch.Export.image.toDrive(image=zb.addBands(nb).unmask(-32768), description="gaza_damage_z",
                                         folder="gaza_project", region=GAZA_GEOM.bounds(), scale=SCALE,
                                         crs=CRS, maxPixels=1e10)
    if start_tasks:
        task.start()
    return task


# ---------------------------------------------------------------- main
def main():
    print("stage 1: sample points and time series", flush=True)
    pts = make_points()
    ts = pull_series(pts)
    spec = pull_spectra(pts)
    print(obs_per_year(ts, pts))

    print("stage 2: local analysis", flush=True)
    var = run_variants(ts, pts)
    summ = summarise(var, ts)
    print(summ.T.to_string())
    chosen = var[(var.group == "crop") & (var.trend == TREND) & (var.method == SD_METHOD)]
    thr = Z_THRESHOLD if Z_THRESHOLD is not None else threshold_for(chosen)[0]
    het = heteroscedasticity(var)
    print("threshold:", round(thr, 3), "\nheteroscedasticity:", het)
    picks = pick_pixels(var, spec)
    plot_pixels(ts, var, picks, pts)
    plot_holdout(var, thr)
    hold = {"threshold": thr, "false_alarm_target": FALSE_ALARM, "heteroscedasticity": het,
            "holdout_rmse_quantiles": chosen.h_rmse.quantile([.1, .5, .9]).round(4).tolist(),
            "holdout_bias_quantiles": chosen.h_bias.quantile([.05, .25, .5, .75, .95]).round(4).tolist(),
            "fit_rmse_median_2017_2021": float(chosen.h_rmse_fit.median()),
            "n_fit_obs_quantiles": chosen.p_n_fit.quantile([.1, .5, .9]).tolist(),
            "window_obs_median": {w: float(chosen[f"p_n_{w}"].median()) for w in WINDOWS},
            "window_share_below_min_obs": {w: float((chosen[f"p_n_{w}"] < MIN_OBS).mean()) for w in WINDOWS},
            "picks": {k: int(v) for k, v in picks.items()}}
    with open(os.path.join(OUT, "holdout_summary.json"), "w") as fh:
        json.dump(hold, fh, indent=1)

    if "--local" in sys.argv:
        return
    print("stage 3: self-check", flush=True)
    self_check(ts, pts)
    print("stage 4: Earth Engine full resolution", flush=True)
    print(area_table(thr).T.to_string())
    thumbnails(thr)
    export_geotiffs(start_tasks="--export" in sys.argv)
    print("Drive export task defined (start with --export).")


if __name__ == "__main__":
    main()
