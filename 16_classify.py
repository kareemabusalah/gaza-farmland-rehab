"""Step 2: land-condition classifier (0 intact, 1 cleared/bare, 2 rubble/structures/earthworks, 3 greenhouse).
Run:  python -I 16_classify.py           (CV comparison, area-sample test, Olofsson areas, wall-to-wall maps; ~15 min)
      python -I 16_classify.py check     (self-check of the area-estimation arithmetic only)
      python -I 16_classify.py compare   (after 09_suitability.py --condition: proxy vs classifier ranking)
Outputs in outputs/classify/. Choices and reasons: notes_step2.md.
Labels are Claude's (model-assisted, from the same S2 composites): accuracy here is agreement, not ground truth.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from rasterio.transform import Affine
from scipy import ndimage, stats
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.metrics import cohen_kappa_score, confusion_matrix, f1_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs", "classify")
LAB = os.path.join(HERE, "outputs", "labels")
FEAT = os.path.join(HERE, "outputs", "features")
X0, Y0, W, H, NODATA = 615800.0, 3496800.0, 3350, 4350, -32768   # shared grid (05_compare_unosat.py)
TR = Affine(10, 0, X0, 0, -10, Y0)
NAMES = {0: "intact", 1: "cleared/bare", 2: "rubble/structures", 3: "greenhouse"}
GOVS = ["North Gaza", "Gaza", "Deir Al-Balah", "Khan Younis", "Rafah"]

LEAK_M = 50          # drop candidates this close to an area-sample point (5x5 windows overlap within 40 m)
GH_R = 15            # m: footprint pixel -> class 3 if this close to a non-destroyed FAO greenhouse point (3-class model)
GH_STATUS = [2, 3, 6]  # FAO-PAL-013 status: 2 severe, 3 moderate, 6 no visible damage (1 destroyed is left to the model)
BLOCK_M = 1000
RECOMMENDED = "3c"   # decided from the greenhouse diagnostics, see notes_step2.md

S2B = ["B2", "B3", "B4", "B8", "B11", "B12", "NDVI", "NDBI", "BSI"]
F_S2 = ([f"s2post_{b}" for b in S2B] + [f"dS2_{b}" for b in S2B] +
        ["nbr_NDVI_mean5", "nbr_NDVI_sd5", "nbr_BSI_mean5", "nbr_BSI_sd5", "z_autumn2025", "d_autumn2025"])
F_S1 = ["s1_VV_2025", "s1_VH_2025", "dVV", "dVH", "VV_minus_VH_2025", "nbr_VV_mean5", "nbr_VV_sd5"]
F_EMB = [f"e{y}_A{i:02d}" for y in (22, 25) for i in range(64)]
# pre-war spring (Mar-May 2023 composite, 07_features.py s2_spring23): separates "bare in autumn but a working field
# every spring" from land that was never cropped. Added 16 Nov after the student's labelling; sampled from the raster.
F_SPR = ["s2spr23_NDVI", "s2spr23_BSI", "dNDVI_post_minus_spr23"]
FSETS = {"S2": F_S2, "S2+S1": F_S2 + F_S1, "S2+S1+spr": F_S2 + F_S1 + F_SPR, "emb": F_EMB, "S2+S1+emb": F_S2 + F_S1 + F_EMB}
# Sets eligible for the map. Embeddings exist at the points only. "S2+S1+spr" is mappable but NOT adopted (16 Nov):
# its map agrees with the student's 100 labels exactly as often as the autumn-only map (69/100, no point changes),
# see 20_spring_compare.py and outputs\classify_spring\. Add it here to reproduce that map.
MAPPABLE = ["S2", "S2+S1"]
assert not {"stratum", "guess_class"} & {f for v in FSETS.values() for f in v}


# ---------------------------------------------------------------- area estimation (Olofsson et al. 2014), self-checked
def olofsson(m, r, map_px, K, ha_per_px=0.01):
    """Error-adjusted area from a sample post-stratified by map class (here a simple random sample, so the
    map classes are post-strata). m, r: map and reference class per sample point; map_px: pixels per map class."""
    m, r = np.asarray(m), np.asarray(r)
    Npx = float(sum(map_px.values()))
    Wi = np.array([map_px[i] for i in range(K)], float) / Npx
    n = np.array([[np.sum((m == i) & (r == j)) for j in range(K)] for i in range(K)], float)
    ni = n.sum(1)
    q = np.divide(n, ni[:, None], out=np.zeros_like(n), where=ni[:, None] > 0)
    p = Wi[:, None] * q                                   # estimated area proportions, rows map, cols reference
    pk = p.sum(0)
    var = np.zeros(K)
    var_oa = 0.0
    for i in range(K):
        if ni[i] > 1:
            var += Wi[i] ** 2 * q[i] * (1 - q[i]) / (ni[i] - 1)
            var_oa += Wi[i] ** 2 * q[i, i] * (1 - q[i, i]) / (ni[i] - 1)
    se = np.sqrt(var)
    A = Npx * ha_per_px
    ua = np.divide(np.diag(n), ni, out=np.full(K, np.nan), where=ni > 0)
    pa = np.divide(np.diag(p), pk, out=np.full(K, np.nan), where=pk > 0)
    return dict(p=pk, se=se, area=pk * A, ci=1.96 * se * A, map_area=Wi * A, ua=ua, pa=pa, oa=np.trace(p),
                oa_ci=1.96 * np.sqrt(var_oa), n_map=ni, n_ref=n.sum(0), unsampled=Wi[ni == 0].sum())


def self_check():
    m = np.r_[np.zeros(10), np.ones(10)].astype(int)
    r = np.r_[[0] * 8, [1] * 2, [0] * 1, [1] * 9]
    o = olofsson(m, r, {0: 60, 1: 40}, 2, ha_per_px=1)
    assert np.allclose(o["p"], [0.6 * .8 + 0.4 * .1, 0.6 * .2 + 0.4 * .9])          # 0.52, 0.48
    assert np.isclose(o["se"][0], np.sqrt(.36 * .8 * .2 / 9 + .16 * .1 * .9 / 9))   # 0.0894
    assert np.isclose(o["se"][0], o["se"][1])                                         # two classes: same SE
    assert np.allclose(o["area"], [52, 48]) and np.isclose(o["oa"], 0.84)
    assert np.allclose(o["ua"], [.8, .9]) and np.isclose(o["pa"][0], .48 / .52)
    o = olofsson([0, 0, 1, 1, 2, 2], [0, 0, 1, 1, 2, 2], {0: 5, 1: 3, 2: 2}, 3)       # perfect map
    assert np.allclose(o["area"], o["map_area"]) and np.allclose(o["se"], 0) and o["oa"] == 1
    assert np.isclose(o["p"].sum(), 1)
    print("self-check passed", flush=True)


# ---------------------------------------------------------------- data
def load_points():
    c = pd.read_parquet(os.path.join(LAB, "candidates_features.parquet")).drop(columns=["stratum", "guess_class"])
    c = c.merge(pd.read_csv(os.path.join(LAB, "claude", "candidates_merged.csv")), on="point_id", validate="1:1")
    a = pd.read_parquet(os.path.join(LAB, "area_sample_features.parquet"))
    a = a.merge(pd.read_csv(os.path.join(LAB, "claude", "area_merged.csv")), on="point_id", validate="1:1")
    g = gpd.read_file(os.path.join(LAB, "area_sample.gpkg"))[["point_id", "label"]].rename(columns={"label": "label_student"})
    a = a.merge(g, on="point_id", validate="1:1")
    # resolved label for area estimation: consensus, else the more confident pass (tie -> A)
    a["label_res"] = np.where(a.agree | (a.conf_A >= a.conf_B), a.label_A, a.label_B)
    d, _ = cKDTree(a[["x", "y"]].to_numpy()).query(c[["x", "y"]].to_numpy())
    c["dist_area_m"] = d
    spr = spring_bands()
    for t in (c, a):
        t["row"] = ((Y0 - t.y) // 10).astype(int)
        t["col"] = ((t.x - X0) // 10).astype(int)
        t["s2spr23_NDVI"], t["s2spr23_BSI"] = spr[0][t.row, t.col], spr[1][t.row, t.col]
        t["dNDVI_post_minus_spr23"] = t.s2post_NDVI - t.s2spr23_NDVI
    return c, a


def spring_bands():
    """NDVI and BSI of the Mar-May 2023 composite on the full grid (NaN where no clear observation)."""
    with rasterio.open(os.path.join(FEAT, "s2_spring23.tif")) as s:
        return [np.where(b == NODATA, np.nan, b / 1e4).astype("float32") for b in (s.read(7), s.read(9))]


def gh_distance(fp):
    """Distance (m) from each footprint pixel to the nearest non-destroyed FAO greenhouse point; inf elsewhere."""
    p = glob.glob(os.path.join(HERE, "data", "unosat_cropland", "FAO-PAL-013*", "*.gdb"))[0]
    gh = gpd.read_file(p, layer="Damage_Sites_Greenhouse_DA_GazaStrip_20241223").to_crs(32636)
    keep = gh[gh.Main_Damage_Site_Class_6.isin(GH_STATUS)]
    fr, fc = np.nonzero(fp)
    d, _ = cKDTree(np.c_[keep.geometry.x, keep.geometry.y]).query(np.c_[X0 + fc * 10 + 5, Y0 - fr * 10 - 5])
    out = np.full((H, W), np.inf, "float32")
    out[fr, fc] = d
    return out, len(gh), len(keep)


def gov_raster():
    gov = gpd.read_file(os.path.join(HERE, "data", "boundaries", "gaza_governorates.gpkg")).to_crs(32636)
    gid = features.rasterize([(g, i + 1) for i, g in enumerate(gov.geometry)], out_shape=(H, W), transform=TR,
                             fill=0, dtype="uint8")
    _, (ir, ic) = ndimage.distance_transform_edt(gid == 0, return_indices=True)
    return gid[ir, ic], gov.adm2_name.tolist(), gov


def grid_features(fp):
    """All non-embedding features for footprint pixels, in the parquet's physical units (same formulas as 08)."""
    def rd(name, scale):
        with rasterio.open(os.path.join(FEAT, name)) as s:
            return [np.where(b == NODATA, np.nan, b / scale).astype("float32") for b in (s.read(i)[fp] for i in range(1, s.count + 1))]
    F = {}
    post, pre = rd("s2_post.tif", 1e4), rd("s2_pre.tif", 1e4)
    for i, b in enumerate(S2B):
        F[f"s2post_{b}"], F[f"dS2_{b}"] = post[i], post[i] - pre[i]
    nb = rd("nbr5_post.tif", 1e4)
    for i, n in enumerate(["NDVI_mean5", "NDVI_sd5", "BSI_mean5", "BSI_sd5"]):
        F[f"nbr_{n}"] = nb[i]
    F["nbr_VV_mean5"], F["nbr_VV_sd5"] = nb[4] * 100, nb[5] * 100       # stored x100, read above as /1e4
    with rasterio.open(os.path.join(HERE, "outputs", "damage", "rasters", "index_autumn2025.tif")) as s:
        z, d = s.read(1)[fp], s.read(3)[fp]
    F["z_autumn2025"] = np.where(z == NODATA, np.nan, z / 100).astype("float32")
    F["d_autumn2025"] = np.where(d == NODATA, np.nan, d / 1e4).astype("float32")
    s1a, s1b = rd("s1_2022.tif", 100), rd("s1_2025.tif", 100)
    F["s1_VV_2025"], F["s1_VH_2025"] = s1b[0], s1b[1]
    F["dVV"], F["dVH"] = s1b[0] - s1a[0], s1b[1] - s1a[1]
    F["VV_minus_VH_2025"] = s1b[0] - s1b[1]
    spr = spring_bands()
    F["s2spr23_NDVI"], F["s2spr23_BSI"] = spr[0][fp], spr[1][fp]
    F["dNDVI_post_minus_spr23"] = F["s2post_NDVI"] - F["s2spr23_NDVI"]
    return F


# ---------------------------------------------------------------- models
def make(model):
    if model == "RF":
        return RandomForestClassifier(n_estimators=400, max_features="sqrt", min_samples_leaf=1, n_jobs=-1, random_state=0)
    return HistGradientBoostingClassifier(learning_rate=0.05, max_iter=250, max_leaf_nodes=15, l2_regularization=1.0,
                                          random_state=0)


def weights(t, scheme):
    """Label-noise handling x class balancing. 'equal': all labels count 1; 'conf': weight confidence/3;
    'drop1': confidence-1 points removed (weight 0)."""
    w = {"equal": np.ones(len(t)), "conf": t.confidence.to_numpy() / 3.0,
         "drop1": (t.confidence.to_numpy() >= 2).astype(float)}[scheme]
    keep = w > 0
    out = np.zeros(len(t))
    out[keep] = w[keep] * compute_sample_weight("balanced", t.label_claude.to_numpy()[keep])
    return out


def fit(t, model, fset, scheme):
    w = weights(t, scheme)
    k = w > 0
    return make(model).fit(t.loc[k, FSETS[fset]].to_numpy(), t.label_claude.to_numpy()[k], sample_weight=w[k])


def cv(t, model, fset, scheme, kind="block", block=BLOCK_M, seed=0):
    """Out-of-fold predictions; spatial blocks (StratifiedGroupKFold) or plain random folds."""
    y = t.label_claude.to_numpy()
    if kind == "block":
        g = (t.x // block).astype(int).astype(str) + "_" + (t.y // block).astype(int).astype(str)
        splits = StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(t, y, g)
    else:
        splits = StratifiedKFold(5, shuffle=True, random_state=seed).split(t, y)
    pred = np.zeros(len(t), int)
    for tr, te in splits:
        pred[te] = fit(t.iloc[tr], model, fset, scheme).predict(t.iloc[te][FSETS[fset]].to_numpy())
    clean = t.confidence.to_numpy() >= 2
    labs = sorted(set(y))
    return pred, dict(oa_clean=np.mean(pred[clean] == y[clean]), f1_clean=f1_score(y[clean], pred[clean], average="macro", labels=labs),
                      oa_all=np.mean(pred == y), f1_all=f1_score(y, pred, average="macro", labels=labs),
                      **{f"f1c_{NAMES[k]}": f1_score(y[clean], pred[clean], labels=[k], average="macro") for k in labs})


def predict(clf, X, gh_d, ncls):
    """Class per row; for the 3-class model, pixels near a non-destroyed FAO greenhouse point become class 3."""
    pr = clf.predict_proba(X)
    c = clf.classes_[pr.argmax(1)]
    if ncls == 3:
        c = np.where(gh_d <= GH_R, 3, c)
    return c, pr.max(1)


def scores(ref, pred, K=4):
    ok = ~pd.isna(ref)
    r, p = np.asarray(ref)[ok].astype(int), np.asarray(pred)[ok].astype(int)
    labs = [k for k in range(K) if (r == k).any() or (p == k).any()]
    return dict(n=int(ok.sum()), oa=np.mean(r == p), kappa=cohen_kappa_score(r, p),
                f1_macro=f1_score(r, p, average="macro", labels=labs),
                **{f"f1_{NAMES[k]}": f1_score(r, p, labels=[k], average="macro") for k in range(K)})


# ---------------------------------------------------------------- main
def main():
    self_check()
    os.makedirs(OUT, exist_ok=True)
    log = []

    def say(*s):
        msg = " ".join(str(x) for x in s)
        print(msg, flush=True)
        log.append(msg)

    cand, area = load_points()
    fp = np.load(os.path.join(FEAT, "cache", "fao_footprint.npz"))["fp"].astype(bool)
    ghd, n_gh_all, n_gh_keep = gh_distance(fp)
    cand["gh_d"] = ghd[cand.row, cand.col]
    area["gh_d"] = ghd[area.row, area.col]
    leak = cand.dist_area_m < LEAK_M
    say(f"candidates {len(cand)}, dropped {leak.sum()} within {LEAK_M} m of an area-sample point -> {(~leak).sum()} for training")
    tr4 = cand[~leak].reset_index(drop=True)
    tr3 = tr4[tr4.label_claude != 3].reset_index(drop=True)
    say("training class counts (4c):", tr4.label_claude.value_counts().sort_index().to_dict(),
        "confidence:", tr4.confidence.value_counts().sort_index().to_dict())

    # ---- greenhouse rule diagnostics on the candidates (training labels, not the test set)
    rows = []
    for st in ([1, 2, 3, 6], GH_STATUS):
        for R in (10, 15, 25, 40):
            sel = (cand.gh_dist_m <= R) if st == [1, 2, 3, 6] else (cand.gh_d <= R)   # gh_dist_m: all statuses (08)
            lab3 = cand.label_claude == 3
            rows.append(dict(statuses=str(st), radius_m=R, flagged=int(sel.sum()), flagged_and_label3=int((sel & lab3).sum()),
                             label3=int(lab3.sum()), precision=(sel & lab3).sum() / max(sel.sum(), 1), recall=(sel & lab3).sum() / lab3.sum()))
    ghtab = pd.DataFrame(rows)
    ghtab.round(3).to_csv(os.path.join(OUT, "greenhouse_rule.csv"), index=False)
    say("FAO greenhouse rule vs Claude class-3 labels on candidates:\n" + ghtab.round(2).to_string(index=False))
    near = cand[cand.gh_dist_m <= 15]
    say("labels of candidates within 15 m of a FAO greenhouse point, by FAO status (1 destroyed):\n" +
        pd.crosstab(near.gh_class, near.label_claude).to_string())

    # ---- 1. CV grid (scores cached per run in cv_cache.json, so an interrupted run resumes; delete it to recompute)
    cpath = os.path.join(OUT, "cv_cache.json")
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}

    def cv_cached(t, *a):
        k = f"{t.label_claude.nunique()}|" + "|".join(map(str, a))
        if k not in cache:
            cache[k] = {kk: float(v) for kk, v in cv(t, *a)[1].items()}
            json.dump(cache, open(cpath, "w"), indent=0)
        return None, cache[k]

    res = []
    for ncls, t in ((4, tr4), (3, tr3)):
        for model in ("RF", "GB"):
            for fset in FSETS:
                for scheme in ("equal", "conf", "drop1"):
                    _, s = cv_cached(t, model, fset, scheme)
                    res.append(dict(ncls=ncls, model=model, features=fset, noise=scheme, cv="block 1 km", **s))
                    say(f"cv {ncls}c {model:2s} {fset:10s} {scheme:5s} f1_clean {s['f1_clean']:.3f} oa_clean {s['oa_clean']:.3f}")
    cvt = pd.DataFrame(res)
    # model and noise scheme chosen once, by mean block-CV macro-F1 over all mappable configs of both class schemes,
    # so the 4- vs 3-class comparison differs only in greenhouse handling; then the feature set per scheme.
    # (single best configs differ by less than the fold-seed spread, ~0.03, so picking them one by one chases noise)
    mp = cvt[cvt.features.isin(MAPPABLE)]
    bm = mp.groupby("model").f1_clean.mean().idxmax()
    bn = mp.groupby("noise").f1_clean.mean().idxmax()
    say("mean block-CV macro-F1, mappable configs: by model", mp.groupby("model").f1_clean.mean().round(3).to_dict(),
        "by noise scheme", mp.groupby("noise").f1_clean.mean().round(3).to_dict())
    best = {}
    for ncls in (4, 3):
        sub = mp[(mp.ncls == ncls) & (mp.model == bm) & (mp.noise == bn)]
        best[ncls] = sub.loc[sub.f1_clean.idxmax(), ["model", "features", "noise"]].to_dict()
        say(f"chosen {ncls}-class config: {best[ncls]}")
    # leakage and block-size check for the chosen configs: random folds, 2 km blocks, other seeds
    for ncls, t in ((4, tr4), (3, tr3)):
        b = best[ncls]
        for kind, blk, seed, lab in (("random", 0, 0, "random"), ("block", 2000, 0, "block 2 km"),
                                     ("block", 1000, 1, "block 1 km seed1"), ("block", 1000, 2, "block 1 km seed2")):
            _, s = cv_cached(t, b["model"], b["features"], b["noise"], kind, blk, seed)
            cvt.loc[len(cvt)] = dict(ncls=ncls, **b, cv=lab, **s)
    cvt.round(4).to_csv(os.path.join(OUT, "cv_results.csv"), index=False)

    # ---- 2/3. fit on all training points, test on the area sample (all configs, for information; choice was made by CV)
    test = []
    fitted = {}
    for ncls, t in ((4, tr4), (3, tr3)):
        for model in ("RF", "GB"):
            for fset in FSETS:
                for scheme in ("equal", "conf", "drop1"):
                    clf = fit(t, model, fset, scheme)
                    p, _ = predict(clf, area[FSETS[fset]].to_numpy(), area.gh_d.to_numpy(), ncls)
                    chosen = best[ncls] == dict(model=model, features=fset, noise=scheme)
                    if chosen:
                        fitted[ncls] = (clf, p)
                    cons = area.agree.to_numpy()
                    for refname, ref in (("consensus", np.where(cons, area.label_A, np.nan)), ("A", area.label_A),
                                         ("B", area.label_B), ("resolved", area.label_res), ("student", area.label_student)):
                        if pd.notna(ref).sum() == 0:
                            continue
                        test.append(dict(ncls=ncls, model=model, features=fset, noise=scheme, chosen=chosen, ref=refname, **scores(ref, p)))
    tst = pd.DataFrame(test)
    tst.round(4).to_csv(os.path.join(OUT, "test_area_sample.csv"), index=False)
    say("area-sample test, chosen configs:\n" + tst[tst.chosen].drop(columns=["chosen"]).round(3).to_string(index=False))

    cms = {}
    for ncls in (4, 3):
        p = fitted[ncls][1]
        area[f"pred_{ncls}c"] = p
        for refname in ("consensus", "A", "B", "resolved", "student"):
            ref = {"consensus": area.label_A.where(area.agree), "A": area.label_A, "B": area.label_B,
                   "resolved": area.label_res, "student": area.label_student}[refname]
            ok = ref.notna().to_numpy()
            if not ok.any():
                continue
            cm = pd.DataFrame(confusion_matrix(ref[ok].astype(int), p[ok], labels=range(4)),
                              index=[f"ref {NAMES[k]}" for k in range(4)], columns=[f"map {NAMES[k]}" for k in range(4)])
            cms[(ncls, refname)] = cm
            cm.to_csv(os.path.join(OUT, f"confusion_{ncls}c_{refname}.csv"))
    say("confusion, 3-class+FAO vs consensus:\n" + cms[(3, "consensus")].to_string())
    say("confusion, 4-class vs consensus:\n" + cms[(4, "consensus")].to_string())
    if area.label_student.notna().any():
        s = area.label_student.notna()
        say(f"student labels: n={s.sum()}, Claude pass A vs student agreement {np.mean(area.label_A[s] == area.label_student[s]):.3f}, "
            f"kappa {cohen_kappa_score(area.label_A[s], area.label_student[s].astype(int)):.3f}")
    else:
        say("student labels: none yet (area_sample.gpkg field 'label' empty); rerun when filled")

    # ---- 4. wall-to-wall maps
    F = grid_features(fp)
    idx = np.full((H, W), -1)
    idx[fp] = np.arange(fp.sum())
    for f in F_S2 + F_S1:                                    # grid features must equal the parquet values at the points
        v = F[f][idx[cand.row, cand.col]]
        assert np.allclose(v, cand[f].to_numpy(), atol=2e-4, equal_nan=True), f
    gid, gnames, gov = gov_raster()
    gfp = gid[fp]
    maps = {}
    ghf = ghd[fp]
    for ncls in (4, 3):
        clf = fitted[ncls][0]
        X = np.column_stack([F[f] for f in FSETS[best[ncls]["features"]]])
        cl, mp = np.empty(len(X), "uint8"), np.empty(len(X), "uint8")
        for i in range(0, len(X), 200_000):
            c, m = predict(clf, X[i:i + 200_000], ghf[i:i + 200_000], ncls)
            cl[i:i + 200_000], mp[i:i + 200_000] = c, np.round(m * 100)
        maps[ncls] = cl
        for name, v in ((f"condition_{ncls}c.tif", cl), (f"condition_{ncls}c_maxprob.tif", mp)):
            a = np.full((H, W), 255, "uint8")
            a[fp] = v
            with rasterio.open(os.path.join(OUT, name), "w", driver="GTiff", height=H, width=W, count=1, dtype="uint8",
                               crs="EPSG:32636", transform=TR, nodata=255, compress="deflate", tiled=True) as dst:
                dst.write(a, 1)
        say(f"{ncls}c map, ha per class:", {NAMES[k]: round((cl == k).sum() / 100) for k in range(4)},
            f"mean max-prob {mp.mean():.0f}%")
    rec = 3 if RECOMMENDED == "3c" else 4
    for suf in ("", "_maxprob"):
        with rasterio.open(os.path.join(OUT, f"condition_{rec}c{suf}.tif")) as s, \
                rasterio.open(os.path.join(OUT, f"condition{suf}.tif"), "w", **s.profile) as dst:
            dst.write(s.read())

    # ---- 3b. Olofsson areas (footprint and per governorate), resolved labels plus A/B sensitivity
    est = []
    for ncls in (4, 3):
        cl = maps[ncls]
        for refname in ("resolved", "A", "B", "student"):
            ref = {"resolved": area.label_res, "A": area.label_A, "B": area.label_B, "student": area.label_student}[refname]
            ok = ref.notna().to_numpy()
            if not ok.any():
                continue
            for g in ["Strip"] + GOVS:
                sel = ok & ((area.governorate == g).to_numpy() if g != "Strip" else True)
                gm = np.ones(len(cl), bool) if g == "Strip" else (gfp == gnames.index(g) + 1)
                o = olofsson(area[f"pred_{ncls}c"].to_numpy()[sel], ref.to_numpy()[sel].astype(int),
                             {k: int((cl[gm] == k).sum()) for k in range(4)}, 4)
                for k in range(4):
                    est.append(dict(ncls=ncls, ref=refname, region=g, cls=NAMES[k], n_sample=int(sel.sum()),
                                    n_ref=int(o["n_ref"][k]), n_map=int(o["n_map"][k]), map_ha=o["map_area"][k],
                                    adj_ha=o["area"][k], ci95_ha=o["ci"][k], ua=o["ua"][k], pa=o["pa"][k], oa=o["oa"],
                                    oa_ci95=o["oa_ci"], unsampled_map_share=o["unsampled"],
                                    flag="n too small" if (o["n_ref"][k] < 5 or o["n_map"][k] < 5) else ""))
    est = pd.DataFrame(est)
    est.round(3).to_csv(os.path.join(OUT, "area_estimates.csv"), index=False)
    view = est[(est.ref == "resolved") & (est.ncls == rec)]
    say(f"Olofsson areas, {rec}-class map, resolved reference labels:\n" +
        view[["region", "cls", "n_sample", "n_ref", "n_map", "map_ha", "adj_ha", "ci95_ha", "ua", "pa", "flag"]].round(2).to_string(index=False))
    sens = est[(est.region == "Strip")].pivot_table(index=["ncls", "cls"], columns="ref", values="adj_ha")
    say("Strip error-adjusted ha by reference pass:\n" + sens.round(0).to_string())

    # ---- importances of the chosen RF/GB (impurity for RF only)
    imp = None
    clf = fitted[rec][0]
    if hasattr(clf, "feature_importances_"):
        imp = pd.Series(clf.feature_importances_, FSETS[best[rec]["features"]]).sort_values(ascending=False)
        imp.round(4).to_csv(os.path.join(OUT, "importance.csv"), header=["importance"])

    json.dump({"chosen": {str(k): v for k, v in best.items()}, "recommended": RECOMMENDED, "leak_m": LEAK_M, "gh_radius_m": GH_R,
               "gh_status": GH_STATUS, "gh_points_all": n_gh_all, "gh_points_used": n_gh_keep, "n_train_4c": len(tr4),
               "n_train_3c": len(tr3), "n_dropped_leak": int(leak.sum()), "footprint_ha": fp.sum() / 100},
              open(os.path.join(OUT, "run_meta.json"), "w"), indent=1)
    open(os.path.join(OUT, "results.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
    plots(cvt, cms, est, maps, fp, gov, rec, imp)


def plots(cvt, cms, est, maps, fp, gov, rec, imp):
    # CV comparison
    fig, ax = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for a, ncls in zip(ax, (4, 3)):
        s = cvt[(cvt.ncls == ncls) & (cvt.cv == "block 1 km")]
        labels = s.model + " " + s.features
        for j, sc in enumerate(("equal", "conf", "drop1")):
            v = s[s.noise == sc]
            a.bar(np.arange(len(v)) + (j - 1) * 0.27, v.f1_clean, 0.27, label=sc)
        a.set_xticks(np.arange(len(labels.unique())))
        a.set_xticklabels(labels.unique(), rotation=45, ha="right", fontsize=8)
        a.set_title(f"{ncls}-class: block-CV macro-F1 (confidence >= 2 points)", fontsize=9)
        a.set_ylim(0.3, 0.9)
        a.grid(axis="y", alpha=.3)
    ax[0].legend(title="label noise", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "cv_comparison.png"), dpi=130)
    plt.close(fig)

    # confusion matrices vs consensus
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for a, ncls in zip(ax, (4, 3)):
        cm = cms[(ncls, "consensus")].to_numpy()
        a.imshow(cm, cmap="Blues")
        for (i, j), v in np.ndenumerate(cm):
            a.text(j, i, v, ha="center", va="center", color="white" if v > cm.max() / 2 else "k")
        a.set_xticks(range(4))
        a.set_yticks(range(4))
        a.set_xticklabels([NAMES[k] for k in range(4)], rotation=30, ha="right", fontsize=8)
        a.set_yticklabels([NAMES[k] for k in range(4)], fontsize=8)
        a.set_xlabel("map")
        a.set_ylabel("reference (A = B)")
        a.set_title(f"{ncls}-class{' + FAO greenhouses' if ncls == 3 else ''}, area sample", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "confusion_area_sample.png"), dpi=130)
    plt.close(fig)

    # map
    cols = ["#31a354", "#d9b77a", "#de2d26", "#6baed6"]
    fig, ax = plt.subplots(1, 2, figsize=(12, 8))
    b = gov.total_bounds
    for a, ncls in zip(ax, (rec, 7 - rec)):
        img = np.full((H, W), np.nan)
        img[fp] = maps[ncls]
        a.imshow(np.ma.masked_invalid(img), cmap=ListedColormap(cols), vmin=0, vmax=3, interpolation="nearest",
                 extent=(X0, X0 + 10 * W, Y0 - 10 * H, Y0))
        gov.boundary.plot(ax=a, color="k", lw=0.5)
        a.set_xlim(b[0] - 500, b[2] + 500)
        a.set_ylim(b[1] - 500, b[3] + 500)
        a.set_xticks([])
        a.set_yticks([])
        a.set_title(f"{ncls}-class{' + FAO greenhouses' if ncls == 3 else ''}{' (recommended)' if ncls == rec else ''}", fontsize=9)
        x, y = b[0] + 500, b[1] + 500
        a.plot([x, x + 5000], [y, y], "k", lw=3)
        a.text(x + 2500, y + 400, "5 km", ha="center", fontsize=8)
    ax[0].legend(handles=[Patch(fc=cols[k], label=NAMES[k]) for k in range(4)], loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "condition_map.png"), dpi=130)
    plt.close(fig)

    # areas: map vs error-adjusted with 95% CI, Strip, recommended model, three reference versions
    s = est[(est.region == "Strip") & (est.ncls == rec)]
    fig, a = plt.subplots(figsize=(8, 4.5))
    xs = np.arange(4)
    m = s[s.ref == "resolved"]
    a.bar(xs - 0.3, m.map_ha, 0.2, color="#bdbdbd", label="map (pixel count)")
    for j, rf in enumerate(("resolved", "A", "B")):
        v = s[s.ref == rf]
        a.bar(xs - 0.1 + j * 0.2, v.adj_ha, 0.2, yerr=v.ci95_ha, capsize=3, label=f"adjusted, ref {rf}")
    a.set_xticks(xs)
    a.set_xticklabels([NAMES[k] for k in range(4)])
    a.set_ylabel("ha (footprint 15,075 ha)")
    a.set_title(f"Error-adjusted area, {rec}-class map, 95% CI (Olofsson et al. 2014)", fontsize=9)
    a.legend(fontsize=8)
    a.grid(axis="y", alpha=.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "area_estimates.png"), dpi=130)
    plt.close(fig)

    if imp is not None:
        fig, a = plt.subplots(figsize=(6, 6))
        imp.head(20).iloc[::-1].plot.barh(ax=a, color="#636363")
        a.set_title("Random-forest impurity importance, top 20", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "importance.png"), dpi=130)
        plt.close(fig)


def compare():
    """Proxy ranking (outputs/suitability_proxy) vs classifier-condition ranking (outputs/suitability)."""
    a = pd.read_csv(os.path.join(HERE, "outputs", "suitability_proxy", "blocks_ranked.csv"))
    b = pd.read_csv(os.path.join(HERE, "outputs", "suitability", "blocks_ranked.csv"))
    m = a.merge(b, on=["block_row", "block_col"], suffixes=("_proxy", "_cls"))
    ta, tb = a.footprint_ha[a.top_decile].sum(), b.footprint_ha[b.top_decile].sum()
    both = m.footprint_ha_proxy[m.top_decile_proxy & m.top_decile_cls].sum()
    lines = [f"ranked blocks: proxy {len(a)} ({a.footprint_ha.sum():.0f} ha), classifier {len(b)} ({b.footprint_ha.sum():.0f} ha), "
             f"in both {len(m)}",
             f"top decile: proxy {ta:.0f} ha, classifier {tb:.0f} ha, overlap {both:.0f} ha ({both / ta:.1%} of proxy top decile)",
             f"Spearman of score on blocks ranked in both: {stats.spearmanr(m.score_proxy, m.score_cls).statistic:.3f}",
             f"Spearman of condition criterion: {stats.spearmanr(m.condition_proxy, m.condition_cls).statistic:.3f}",
             "top decile ha by governorate (proxy -> classifier):"]
    for g in GOVS:
        lines.append(f"  {g}: {a.footprint_ha[a.top_decile & (a.governorate == g)].sum():.0f} -> "
                     f"{b.footprint_ha[b.top_decile & (b.governorate == g)].sum():.0f}")
    for f in ("run_meta.json",):
        sa = json.load(open(os.path.join(HERE, "outputs", "suitability_proxy", f)))["strata_ha"]
        sb = json.load(open(os.path.join(HERE, "outputs", "suitability", f)))["strata_ha"]
        lines.append("strata ha (proxy -> classifier): " + ", ".join(f"{k}: {sa[k]:.0f} -> {sb[k]:.0f}" for k in sa))
    open(os.path.join(OUT, "suitability_change.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    arg = sys.argv[1:2]
    if arg == ["check"]:
        self_check()
    elif arg == ["compare"]:
        compare()
    else:
        main()
