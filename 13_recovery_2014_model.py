"""Step 3, exploratory only: what went with NDVI recovery of patches flagged after the 2014 conflict,
and do placebo-year patches (flagged by the same rule in 2019 and 2020) "recover" the same way?
Does NOT feed the Step 4 ranking. Write-up: notes_step3_model.md.

Run:  python -I 13_recovery_2014_model.py          (EE extraction cached in outputs/recovery/model/patches.csv)
      python -I 13_recovery_2014_model.py fresh    (redo the EE extraction)

Units: connected patches (8-conn, >= 5 px) of the Sep-Nov flag from 04_recovery_feasibility.py.
Outcome: years until the same-season (Sep-Nov) patch-mean anomaly da is back to >= -0.05 against
the same pre-damage climatology; right-censored at the last clean Sep-Nov before Oct 2023.
"""
import importlib
import os
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from lifelines.utils import concordance_index
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "outputs", "recovery", "model")
os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(HERE, "data")

REC_DA, REC_Z = -0.05, -1.0      # recovered: da >= -0.05 (main); z >= -1 (sensitivity)
H = 2                            # common horizon in years: P2020 has only 2 clean Sep-Nov seasons before Oct 2023
X = ["pre_ndvi10", "depth10", "log2_size", "dist_border_km"]   # pre-specified; all exist for 2025 land
FOLLOW = {"C2014": range(2015, 2023), "P2019jul": range(2020, 2023), "P2020jul": range(2021, 2023)}
BUFFER_M = 300
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


# ---------- 1. EE extraction (one row per patch) ----------
def extract():
    m = importlib.import_module("04_recovery_feasibility")   # reuse its collections, flag rule and anomaly
    ee = m.ee
    unosat = ee.Image(0).paint(m._to_ee(os.path.join(m.UNOSAT14, "Damaged_Agricultural_Areas.shp"), 15, 5), 1)
    red = ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True)
    out = []
    for name, kind, wins in m.CASES:
        if name not in FOLLOW:
            continue
        _, m1, m2, refy, posty, col = wins[0]
        flag = m.immediate_flag(wins).selfMask()
        patch = flag.updateMask(flag.connectedPixelCount(1024, True).gte(5)).toInt()
        vec = patch.reduceToVectors(geometry=m.GAZA_GEOM, crs=m.CRS, scale=m.SCALE, eightConnected=True,
                                    geometryType="polygon", maxPixels=1e9)
        da0, z0, _ = m.window_anom(m1, m2, refy, posty, col)
        pre = ee.ImageCollection([m.safe(col.filterDate(f"{y}-{m1:02d}-01", f"{y}-{m2 + 1:02d}-01"), "median")
                                  for y in refy]).mean()
        bands = [da0.rename("da_dmg"), z0.rename("z_dmg"), pre.rename("pre_ndvi"), m.DIST.rename("dist_border"),
                 unosat.rename("unosat"), ee.Image.pixelCoordinates(ee.Projection(m.CRS))]  # metres, not m.PROJ (pixel units)
        for y in FOLLOW[name]:
            da, z, _ = m.window_anom(m1, m2, refy, y, col)
            bands += [da.rename(f"da_{y}"), z.rename(f"z_{y}")]
        fc = ee.Image.cat(bands).reduceRegions(vec, red, scale=m.SCALE, crs=m.CRS, tileScale=4)
        rows = [f["properties"] for f in fc.map(lambda f: ee.Feature(None, f.toDictionary())).getInfo()["features"]]
        df = pd.DataFrame(rows).assign(case=name, kind=kind)
        say(name, "patches:", len(df), "px:", df.da_dmg_count.sum())
        out.append(df)
    return pd.concat(out, ignore_index=True)


def load():
    p = os.path.join(OUT, "patches.csv")
    if "fresh" in sys.argv or not os.path.exists(p):
        extract().to_csv(p, index=False)
    d = pd.read_csv(p)
    g = gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d.x_mean, d.y_mean), crs=32636)
    gov = gpd.read_file(os.path.join(DATA, "boundaries", "gaza_governorates.gpkg")).to_crs(32636)
    g = gpd.sjoin_nearest(g, gov[["adm2_name", "geometry"]], how="left").drop(columns="index_right")
    g = g[~g.index.duplicated()]
    roads = gpd.read_file(os.path.join(DATA, "osm", "roads.gpkg"))
    # ponytail: 2026 OSM snapshot, primary+secondary only (the network that predates 2014); univariate use only
    main = roads[roads.highway.isin(["primary", "secondary"])].to_crs(32636).union_all()
    d = pd.DataFrame(g.drop(columns="geometry"))
    d["dist_road_km"] = g.distance(main).values / 1000
    d["pre_ndvi10"] = d.pre_ndvi_mean * 10                 # HR per +0.1 NDVI of pre-damage Sep-Nov greenness
    d["depth10"] = -d.da_dmg_mean * 10                     # HR per 0.1 deeper loss
    d["log2_size"] = np.log2(d.da_dmg_count)               # HR per doubling of patch size
    d["dist_border_km"] = d.dist_border_mean / 1000
    d["unosat_frac"] = d.unosat_mean
    d["block"] = (d.x_mean // 1000).astype(int).astype(str) + "_" + (d.y_mean // 1000).astype(int).astype(str)
    return d.reset_index(drop=True)


def survival(d, var="da", thr=REC_DA, horizon=None):
    """(T, E): first follow-up year with patch-mean var >= thr; else censored at last observed year."""
    T, E = [], []
    for _, r in d.iterrows():
        ys = list(FOLLOW[r.case])[:horizon]
        t, e = 0, 0
        for k, y in enumerate(ys, 1):
            v = r[f"{var}_{y}_mean"]
            if pd.notna(v):
                t = k
                if v >= thr:
                    e = 1
                    break
        T.append(t)
        E.append(e)
    return d.assign(T=T, E=E)


# ---------- 2. models ----------
def cox(d, cols, label):
    cph = CoxPHFitter().fit(d[cols + ["T", "E", "block"]], "T", "E", cluster_col="block")
    s = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)
    s.columns = ["HR", "lo95", "hi95", "p"]
    say(f"\nCox [{label}] n={len(d)} events={int(d.E.sum())} (cluster-robust by 1 km block)\n{s.to_string()}")
    return s.assign(model=label, n=len(d), events=int(d.E.sum())).reset_index()


def boot_auc(y, p, blocks, n=2000):
    rng = np.random.default_rng(0)
    ub = np.unique(blocks)
    idx = {b: np.flatnonzero(blocks == b) for b in ub}
    a = []
    for _ in range(n):
        s = np.concatenate([idx[b] for b in rng.choice(ub, len(ub))])
        if 0 < y[s].mean() < 1:
            a.append(roc_auc_score(y[s], p[s]))
    return np.percentile(a, [2.5, 97.5])


def cv(d, cols, label, scheme="block5"):
    """Out-of-fold skill. Logistic on recovered-by-H; Cox C-index on full follow-up (uses T/E columns)."""
    y = d.rec_H.to_numpy()
    xy = d[["x_mean", "y_mean"]].to_numpy()
    groups = d.block if scheme == "block5" else d.adm2_name
    split = GroupKFold(5) if scheme == "block5" else LeaveOneGroupOut()
    p, p0, risk = (np.full(len(d), np.nan) for _ in range(3))
    for tr, te in split.split(d, y, groups):
        near = np.hypot(xy[tr, None, 0] - xy[None, te, 0], xy[tr, None, 1] - xy[None, te, 1]).min(1)
        tr = tr[near >= BUFFER_M]                       # 300 m gap between training and test patches
        lr = make_pipeline(StandardScaler(), LogisticRegression()).fit(d.iloc[tr][cols], y[tr])
        p[te] = lr.predict_proba(d.iloc[te][cols])[:, 1]
        p0[te] = y[tr].mean()                           # no-predictor baseline: training prevalence
        c = CoxPHFitter(penalizer=0.01).fit(d.iloc[tr][cols + ["T", "E"]], "T", "E")
        risk[te] = c.predict_partial_hazard(d.iloc[te][cols]).to_numpy()
    lo, hi = boot_auc(y, p, d.block.to_numpy())
    bs, bs0 = np.mean((p - y) ** 2), np.mean((p0 - y) ** 2)
    r = {"set": label, "scheme": scheme, "predictors": "+".join(cols), "n": len(d), "rec_by_H": int(y.sum()),
         "AUC_oof": round(roc_auc_score(y, p), 3), "AUC_lo95": round(lo, 3), "AUC_hi95": round(hi, 3),
         "Brier": round(bs, 4), "Brier_baseline": round(bs0, 4), "Brier_skill": round(1 - bs / bs0, 3),
         "Cox_C_oof": round(concordance_index(d["T"], -risk, d["E"]), 3)}
    say(r)
    return r


# ---------- 3. run ----------
def main():
    d = load()
    say("patches per case:", d.case.value_counts().to_dict())
    say("patch px (median) per case:", d.groupby("case").da_dmg_count.median().to_dict())
    say("UNOSAT-touching patches (>=10% of px):", d[d.unosat_frac >= 0.1].groupby("case").size().to_dict())
    say("\npredictor medians by case:\n" + d.groupby("case")[X + ["dist_road_km", "unosat_frac"]].median().round(3).to_string())

    full = survival(d)                                       # full follow-up per case
    hz = survival(d, horizon=H)
    full["rec_H"] = hz.E.values
    c14 = full[full.case == "C2014"].copy()
    pla = full[full.case != "C2014"].copy()

    # KM per case (full follow-up) and by group within 2014
    km_rows = []
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5), sharey=True)
    groups = [("case", full, full.case),
              ("2014: distance to border", c14, pd.cut(c14.dist_border_km, [0, 0.5, 3, 99], labels=["<0.5 km", "0.5-3 km", ">3 km"])),
              ("2014: UNOSAT 2014 damage polygon", c14, np.where(c14.unosat_frac >= 0.1, "touches UNOSAT", "no UNOSAT"))]
    for ax, (title, dd, g) in zip(axs, groups):
        g = pd.Series(np.asarray(g), index=dd.index)
        for lab in sorted(g.dropna().unique()):
            s = dd[g == lab]
            km = KaplanMeierFitter().fit(s["T"], s["E"], label=f"{lab} (n={len(s)})")
            km.plot_survival_function(ax=ax, ci_show=True)
            ci = km.confidence_interval_survival_function_
            for t in km.survival_function_.index:
                km_rows.append({"panel": title, "group": lab, "n": len(s), "year": t,
                                "share_unrecovered": round(km.survival_function_.iloc[:, 0][t], 3),
                                "lo95": round(ci.iloc[:, 0][t], 3), "hi95": round(ci.iloc[:, 1][t], 3)})
        lr = multivariate_logrank_test(dd["T"], g, dd["E"])
        say(f"logrank [{title}] p={lr.p_value:.3g}")
        ax.set_title(f"{title}\nlogrank p={lr.p_value:.2g}", fontsize=10)
        ax.set_xlabel("Sep-Nov seasons after damage")
    axs[0].set_ylabel("share of patches not yet back to expected NDVI")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "km_curves.png"), dpi=120)
    plt.close()
    km = pd.DataFrame(km_rows)
    km.to_csv(os.path.join(OUT, "km.csv"), index=False)
    say("\nKM share unrecovered by year:\n" + km[km.panel == "case"].to_string(index=False))

    # recovered-by-H: conflict vs placebo, same horizon for all
    say("\nrecovered by year", H, "(da >= -0.05):", full.groupby("case").rec_H.agg(["sum", "count", "mean"]).round(3).to_dict("index"))
    zs = survival(d, "z", REC_Z, H)
    say("sensitivity, recovered by year", H, "(z >= -1):", zs.groupby("case").E.mean().round(3).to_dict())
    say("2014 recovered by 5 years (da):", round(survival(d[d.case == "C2014"], horizon=5).E.mean(), 3))

    # Cox: effect sizes
    pooled = hz.copy()
    pooled["conflict"] = (pooled.case == "C2014").astype(int)
    cox_tabs = [cox(c14, X, "2014, full follow-up (8 seasons)"),
                cox(hz[hz.case == "C2014"], X, f"2014, first {H} seasons"),
                cox(hz[hz.case != "C2014"].assign(p2020=lambda t: (t.case == "P2020jul").astype(int)),
                    X + ["p2020"], f"placebo 2019+2020, first {H} seasons"),
                cox(pooled, ["conflict"], f"pooled, first {H} seasons, unadjusted"),
                cox(pooled, ["conflict"] + X, f"pooled, first {H} seasons, adjusted")]
    for v in ["dist_road_km", "unosat_frac"]:
        cox_tabs.append(cox(c14, [v], f"2014 univariate {v}"))
    pd.concat(cox_tabs).to_csv(os.path.join(OUT, "cox.csv"), index=False)

    # CV skill vs no-predictor baseline, 2014 and placebo, same pipeline
    say("\nCV (recovered by year 2 logistic; Cox C-index on full follow-up):")
    rows = [cv(c14, X, "C2014"), cv(c14, X, "C2014", "logo"), cv(c14, ["depth10"], "C2014"),
            cv(c14, ["pre_ndvi10"], "C2014"), cv(pla, X, "placebo"), cv(pla, ["depth10"], "placebo")]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "cv.csv"), index=False)

    full.drop(columns=[c for c in full.columns if c.endswith("_count") and c != "da_dmg_count"]).to_csv(
        os.path.join(OUT, "patches_outcome.csv"), index=False)
    with open(os.path.join(OUT, "results.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
