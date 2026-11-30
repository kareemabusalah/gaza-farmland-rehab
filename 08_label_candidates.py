"""Step 2 labelling: stratified candidate points (for hand labelling, NOT labels) and an independent simple random area sample.
Run: python 08_label_candidates.py        (seeded; rerun gives the same points)
Outputs in outputs/labels/: candidates.gpkg, candidates_features.parquet, area_sample.gpkg, area_sample_features.parquet, README.md
"""
import importlib
import glob
import json
import os
import warnings

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from scipy import ndimage
from scipy.spatial import cKDTree
from shapely.geometry import Point

from common import ee

warnings.filterwarnings("ignore")
f7 = importlib.import_module("07_features")
c5 = f7.c5
H, W, X0, Y0, NODATA = f7.H, f7.W, f7.X0, f7.Y0, f7.NODATA
HERE = f7.HERE
OUT = os.path.join(HERE, "outputs", "labels")
os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(HERE, "data")
SEED_CAND, SEED_AREA = 2025, 7
THR = -1.31            # Step 1 index threshold given in the brief
N_CAND, N_AREA = 800, 300
MIN_DIST_PX = 3        # 30 m
STRATA = ["random", "greenhouse", "rubble", "cleared", "disagree", "intact"]  # draw order (random first keeps it clean)
GUESS = {"intact": 0, "cleared": 1, "rubble": 2, "greenhouse": 3, "disagree": None, "random": None}
WINS = list(c5.WINDOWS)


def read(name):
    return f7.read(name)


def pix_centres(r, c):
    return X0 + 10 * c + 5.0, Y0 - 10 * r - 5.0


def main():
    fp, dam, layer = f7.footprint()
    # ---- governorate raster (nearest governorate for the few footprint pixels outside the polygons)
    gov = gpd.read_file(c5.GOV).to_crs(32636)
    names = gov.adm2_name.tolist()
    gid = features.rasterize([(g, i + 1) for i, g in enumerate(gov.geometry)], out_shape=(H, W), transform=c5.TR,
                             fill=0, dtype="uint8")
    outside = fp & (gid == 0)
    _, (ir, ic) = ndimage.distance_transform_edt(gid == 0, return_indices=True)
    gid_f = gid.copy()
    gid_f[outside] = gid[ir[outside], ic[outside]]

    # ---- rasters
    s2p, s2r, s1a, s1b, nb = read("s2_post"), read("s2_pre"), read("s1_2022"), read("s1_2025"), read("nbr5_post")
    idx = {w: read_idx(w) for w in WINS}
    z25 = np.where(idx["autumn2025"][0] == NODATA, np.nan, idx["autumn2025"][0] / 100.0)
    obs25 = idx["autumn2025"][1] >= c5.MIN_OBS
    z25 = np.where(obs25, z25, np.nan)
    ok = lambda *a: np.logical_and.reduce([x != NODATA for x in a])  # noqa: E731
    v_s2 = ok(*s2p[:9], *s2r[:9])
    v_s1 = ok(s1a[0], s1a[1], s1b[0], s1b[1])
    dndbi = np.where(v_s2, (s2p[7].astype(float) - s2r[7]) / 1e4, np.nan)
    dvv = np.where(v_s1, (s1b[0].astype(float) - s1a[0]) / 100.0, np.nan)

    # ---- UNOSAT points
    bpath = glob.glob(os.path.join(DATA, "unosat_cda", "*", "*.gdb"))[0]
    b = gpd.read_file(bpath, layer="Damage_Sites_GazaStrip_20251011", columns=["Main_Damage_Site_Class_14"]).to_crs(32636)
    # coding assumed: 1 Destroyed, 2 Severe damage (see data/README.md, inferred from the 2014 legend)
    b = b[b.Main_Damage_Site_Class_14.isin([1, 2])]
    bxy = np.c_[b.geometry.x, b.geometry.y]
    ghp = glob.glob(os.path.join(DATA, "unosat_cropland", "FAO-PAL-013*", "*.gdb"))[0]
    gh = gpd.read_file(ghp, layer="Damage_Sites_Greenhouse_DA_GazaStrip_20241223").to_crs(32636)
    gxy = np.c_[gh.geometry.x, gh.geometry.y]

    fr, fc = np.nonzero(fp)
    fx, fy = pix_centres(fr, fc)
    pxy = np.c_[fx, fy]
    d_b, _ = cKDTree(bxy).query(pxy)
    d_g, ig = cKDTree(gxy).query(pxy)
    dist_b = np.full((H, W), np.inf, "float32")
    dist_g = np.full((H, W), np.inf, "float32")
    dist_b[fr, fc], dist_g[fr, fc] = d_b, d_g
    gh_cls = np.zeros((H, W), "int16")
    gh_cls[fr, fc] = gh.Main_Damage_Site_Class_6.to_numpy()[ig]

    # ---- strata masks
    dv = dam & ~np.isnan(dndbi) & ~np.isnan(dvv)
    t_ndbi, t_vv = np.percentile(dndbi[dv], 100 / 3), np.percentile(dvv[dv], 100 / 3)
    t_vv90 = np.percentile(dvv[dam & ~np.isnan(dvv)], 90)
    masks = {
        "random": fp,
        "greenhouse": fp & (dist_g <= 15),
        "rubble": dam & ((dist_b <= 30) | (dvv >= t_vv90)),
        "cleared": dam & (z25 < -2) & (dndbi <= t_ndbi) & (dvv <= t_vv),
        "disagree": dam & (z25 > THR),
        "intact": fp & ~dam & (z25 > THR),
    }
    for k, m in masks.items():
        m &= (v_s2 & v_s1) if k != "random" else m  # features must exist (no gaps in this run anyway)
    n_each = {s: N_CAND // 6 + (1 if i < N_CAND % 6 else 0) for i, s in enumerate(["intact", "cleared", "rubble", "greenhouse", "disagree", "random"])}

    rng = np.random.default_rng(SEED_CAND)
    taken = np.zeros((H, W), bool)
    picks = []  # (stratum, r, c)
    avail = {}
    for s in STRATA:
        m = masks[s]
        avail[s] = {n: int((m & (gid_f == i + 1)).sum()) for i, n in enumerate(names)}
        if s == "random":  # simple random draw across the footprint, no governorate balancing
            got = draw(m, n_each[s], rng, taken)
        else:
            got = draw_by_gov(m, gid_f, n_each[s], rng, taken, len(names))
        picks += [(s, r, c) for r, c in got]
        print(s, "wanted", n_each[s], "got", len(got), "eligible px", int(m.sum()), flush=True)
    pts = pd.DataFrame(picks, columns=["stratum", "r", "c"])

    # ---- area sample: simple random over footprint, nothing but the footprint matters
    rng2 = np.random.default_rng(SEED_AREA)
    flat = np.flatnonzero(fp.ravel())
    sel = rng2.choice(flat, N_AREA, replace=False)
    area = pd.DataFrame({"r": sel // W, "c": sel % W})

    # ---- tables
    cand = build_table(pts, gid_f, names, s2p, s2r, s1a, s1b, nb, idx, dist_b, dist_g, gh_cls, z25, dam, outside)
    area_t = build_table(area, gid_f, names, s2p, s2r, s1a, s1b, nb, idx, dist_b, dist_g, gh_cls, z25, dam, outside)
    cand.insert(1, "stratum", pts.stratum.values)
    cand.insert(2, "guess_class", pd.array([GUESS[s] for s in pts.stratum], dtype="Int64"))
    cand.insert(0, "point_id", [f"C{i:04d}" for i in range(1, len(cand) + 1)])
    area_t.insert(0, "point_id", [f"A{i:04d}" for i in range(1, len(area_t) + 1)])

    # near-candidate flag for the area sample (geometry only; informational, lets training drop leaked neighbours)
    near = cKDTree(cand[["x", "y"]].to_numpy()).query(area_t[["x", "y"]].to_numpy())[0] <= 30
    area_t["near_candidate_30m"] = near.astype(int)

    # ---- embeddings at the points (EE, point sampling only)
    emb = sample_embeddings(pd.concat([cand[["point_id", "x", "y"]], area_t[["point_id", "x", "y"]]]))
    cand_f = cand.merge(emb, on="point_id", how="left")
    area_f = area_t.merge(emb, on="point_id", how="left")
    write(cand, cand_f, "candidates", "candidates_features.parquet", True)
    write(area_t, area_f, "area_sample", "area_sample_features.parquet", False)
    write_readme(pts, cand, area_t, names, n_each, avail, dict(t_ndbi=t_ndbi, t_vv=t_vv, t_vv90=t_vv90),
                 len(b), len(gh), gh_cls, masks, layer, int(outside.sum()), emb)


def read_idx(w):
    with rasterio.open(os.path.join(HERE, "outputs", "damage", "rasters", f"index_{w}.tif")) as s:
        return s.read()


def draw(mask, n, rng, taken):
    """Sequential random draw of up to n pixels from mask, >= 30 m apart from everything already taken."""
    cand = np.flatnonzero(mask.ravel() & ~taken.ravel())
    rng.shuffle(cand)
    got = []
    for f in cand:
        r, c = divmod(int(f), W)
        if taken[max(r - 2, 0):r + 3, max(c - 2, 0):c + 3].any():  # 5x5 box = every offset closer than 30 m
            continue
        taken[r, c] = True
        got.append((r, c))
        if len(got) == n:
            break
    return got


def draw_by_gov(mask, gid, n, rng, taken, ng):
    """Equal share per governorate; a governorate that runs out hands its remainder to the others."""
    got = []
    for _ in range(6):
        need = n - len(got)
        if need <= 0:
            break
        cap = np.array([int((mask & ~taken & (gid == g + 1)).sum()) for g in range(ng)])
        quota = np.zeros(ng, int)
        left = need
        active = [g for g in range(ng) if cap[g] > 0]
        while left > 0 and active:  # water-filling
            share = max(left // len(active), 1)
            for g in list(active):
                add = min(share, cap[g] - quota[g], left)
                quota[g] += add
                left -= add
                if quota[g] >= cap[g]:
                    active.remove(g)
                if left == 0:
                    break
        before = len(got)
        for g in range(ng):
            if quota[g]:
                got += draw(mask & (gid == g + 1), int(quota[g]), rng, taken)
        if len(got) == before:
            break
    return got


def build_table(pts, gid_f, names, s2p, s2r, s1a, s1b, nb, idx, dist_b, dist_g, gh_cls, z25, dam, outside):
    r, c = pts.r.to_numpy(), pts.c.to_numpy()
    x, y = pix_centres(r, c)
    t = pd.DataFrame({"x": x, "y": y, "row": r, "col": c})
    t["governorate"] = [names[g - 1] for g in gid_f[r, c]]
    t["gov_outside_polygon"] = outside[r, c].astype(int)
    t["fao_damaged"] = dam[r, c].astype(int)
    f = lambda a, sc: np.where(a[r, c] == NODATA, np.nan, a[r, c] / sc)  # noqa: E731
    bn = ["B2", "B3", "B4", "B8", "B11", "B12", "NDVI", "NDBI", "BSI"]
    for i, n in enumerate(bn):
        sc = 1e4
        t[f"s2post_{n}"], t[f"s2pre_{n}"] = f(s2p[i], sc), f(s2r[i], sc)
        t[f"dS2_{n}"] = t[f"s2post_{n}"] - t[f"s2pre_{n}"]
    t["s2post_n_clear"], t["s2pre_n_clear"] = s2p[9][r, c], s2r[9][r, c]
    for k, a in (("2022", s1a), ("2025", s1b)):
        t[f"s1_VV_{k}"], t[f"s1_VH_{k}"], t[f"s1_angle_{k}"] = f(a[0], 100), f(a[1], 100), f(a[2], 100)
        t[f"s1_n_{k}"] = a[3][r, c]
    t["dVV"], t["dVH"] = t.s1_VV_2025 - t.s1_VV_2022, t.s1_VH_2025 - t.s1_VH_2022
    t["VV_minus_VH_2025"] = t.s1_VV_2025 - t.s1_VH_2025
    for i, n in enumerate(["NDVI_mean5", "NDVI_sd5", "BSI_mean5", "BSI_sd5", "VV_mean5", "VV_sd5"]):
        t[f"nbr_{n}"] = f(nb[i], 100 if n.startswith("VV") else 1e4)
    for w in WINS:
        t[f"z_{w}"], t[f"n_{w}"], t[f"d_{w}"] = f(idx[w][0], 100), idx[w][1][r, c], f(idx[w][2], 1e4)
    t["bldg_dist_m"] = np.where(np.isfinite(dist_b[r, c]), dist_b[r, c], np.nan)  # nearest destroyed/severe building point
    t["gh_dist_m"] = dist_g[r, c]
    t["gh_class"] = np.where(dist_g[r, c] <= 15, gh_cls[r, c], 0)  # status of nearest greenhouse point if within 15 m, else 0
    return t


def sample_embeddings(pts):
    lon_lat = gpd.GeoSeries(gpd.points_from_xy(pts.x, pts.y), crs=32636).to_crs(4326)
    out = []
    for yr in (2022, 2025):
        img = (ee.ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL").filterDate(f"{yr}-01-01", f"{yr + 1}-01-01").mosaic())
        bands = img.bandNames().getInfo()
        rows = []
        ids = pts.point_id.tolist()
        for i in range(0, len(ids), 400):
            fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([g.x, g.y]), {"point_id": pid})
                                       for pid, g in zip(ids[i:i + 400], lon_lat.iloc[i:i + 400])])
            res = img.sampleRegions(fc, scale=10, tileScale=4).getInfo()["features"]
            rows += [dict(p["properties"]) for p in res]
        d = pd.DataFrame(rows).rename(columns={b: f"e{str(yr)[2:]}_{b}" for b in bands})
        out.append(d.set_index("point_id"))
    return pd.concat(out, axis=1).reset_index()


def write(t, tf, name, pq, with_cand):
    keep = ["point_id"] + (["stratum", "guess_class"] if with_cand else []) + ["governorate"]
    key = ["fao_damaged", "z_autumn2025", "s2post_NDVI", "s2post_NDBI", "s2post_BSI", "dS2_NDBI", "s1_VV_2025", "dVV",
           "bldg_dist_m", "gh_dist_m", "gh_class"]
    extra = ["gov_outside_polygon"] + (["near_candidate_30m"] if not with_cand else [])
    g = t[keep + extra + key].copy()
    g["label"] = pd.array([pd.NA] * len(g), dtype="Int64")
    g["note"] = pd.array([pd.NA] * len(g), dtype="string")
    g = gpd.GeoDataFrame(g, geometry=gpd.points_from_xy(t.x, t.y), crs=32636)
    p = os.path.join(OUT, f"{name}.gpkg")
    if os.path.exists(p):
        os.remove(p)
    g.to_file(p, layer=name, driver="GPKG")
    tf.drop(columns=["row", "col"]).to_parquet(os.path.join(OUT, pq), index=False)


def write_readme(pts, cand, area_t, names, n_each, avail, th, nb, ngh, gh_cls, masks, layer, n_out, emb):
    ct = pd.crosstab(cand.stratum, cand.governorate).reindex(index=["intact", "cleared", "rubble", "greenhouse", "disagree", "random"],
                                                          columns=names, fill_value=0)
    ct["total"] = ct.sum(axis=1)
    ct.loc["all"] = ct.sum()
    ct["wanted"] = [n_each.get(s, N_CAND) for s in ct.index]
    ct["shortfall"] = ct.wanted - ct.total
    av = pd.DataFrame(avail).T.reindex(["intact", "cleared", "rubble", "greenhouse", "disagree", "random"])
    av["total_px"] = [int(masks[s].sum()) for s in av.index]
    at = area_t.governorate.value_counts().reindex(names, fill_value=0)
    gcls = cand[cand.stratum == "greenhouse"].gh_class.value_counts().to_dict()
    emb_n = int(emb.drop(columns="point_id").notna().all(axis=1).sum())
    md = lambda df: df.to_markdown() if hasattr(df, "to_markdown") else "```\n" + df.to_string() + "\n```"  # noqa: E731
    try:
        import tabulate  # noqa: F401
    except ImportError:
        md = lambda df: "```\n" + df.to_string() + "\n```"  # noqa: E731
    txt = f"""# Labelling sets

Made by `08_label_candidates.py`. Everything is seeded and reproducible: candidates `numpy.random.default_rng({SEED_CAND})`, area sample
`numpy.random.default_rng({SEED_AREA})`. All points are 10 m pixel centres on the shared grid (EPSG:32636), inside the FAO-UNOSAT
footprint (union of both classes in layer `{layer}`, July 2025 release). Footprint pixels outside the OCHA governorate polygons
({n_out:,} px) take the nearest governorate (flag `gov_outside_polygon`).

**`guess_class` is a stratification heuristic, not a label. Do not train or evaluate anything on it.** The truth goes in `label`
(integer 0-3, or leave empty if you cannot tell) and `note` (text).

## 1. `candidates.gpkg` ({len(cand)} points, hand labelling and active learning)

Fields: `point_id`, `stratum`, `guess_class`, `governorate`, `gov_outside_polygon`, `fao_damaged` (1 = FAO-UNOSAT damaged cropland),
`z_autumn2025` (Step 1 index), post-war `s2post_NDVI/NDBI/BSI`, `dS2_NDBI` (post minus pre), `s1_VV_2025` (dB), `dVV` (2025 minus 2022, dB),
`bldg_dist_m` (m to nearest UNOSAT building point rated destroyed or severe), `gh_dist_m` (m to nearest greenhouse point),
`gh_class` (greenhouse point class if within 15 m, else 0), then empty `label` (Int64) and `note` (text).
`candidates_features.parquet` has every feature in physical units (reflectance 0-1, indices, dB, index z-score) for each point:
S2 post/pre bands, indices and change (`dS2_*`), S1 2022/2025 VV, VH, angle, scene counts, `dVV`, `dVH`, `VV_minus_VH_2025`, 5x5 neighbourhood
features (`nbr_*`), the four Step 1 windows (`z_`, `n_`, `d_`), and AlphaEarth embeddings `e22_A00..A63` and `e25_A00..A63`
({emb_n} of {len(emb)} points have both years non-null). Embeddings are sampled with `sampleRegions` at scale 10 at the point; their pixel grid
is not the S2 grid, so the value is that of the embedding pixel containing the point centre.

### How the points were drawn
Pixels eligible for each stratum are found on the grid; a point is accepted only if no already accepted point (any stratum) is within 30 m
(5x5 pixel box, so Chebyshev distance of 3 px = 30 m is allowed, closer is not). Strata were drawn in the order random, greenhouse, rubble, cleared,
disagree, intact. A pixel belongs to one stratum only (the first one that drew it). Quota per stratum: 134, 134, 133, 133, 133, 133 (intact, cleared,
rubble, greenhouse, disagree, random). Within a stratum (except random) each governorate gets an equal share; a governorate with too few eligible pixels
hands the remainder to the others. The random stratum is a plain simple random draw (no governorate balancing), so it follows the footprint's
geography.

| Stratum | Rule | guess_class |
|---|---|---|
| intact | FAO-UNOSAT non-affected and autumn 2025 index z > {THR} (observed, n >= {c5.MIN_OBS}) | 0 |
| cleared | FAO-UNOSAT damaged, z < -2, and both dS2_NDBI <= {th['t_ndbi']:.4f} and dVV <= {th['t_vv']:.2f} dB (lowest third of damaged pixels each) | 1 |
| rubble | FAO-UNOSAT damaged and (within 30 m of a UNOSAT building point of class 1 or 2 at the latest epoch, or dVV >= {th['t_vv90']:.2f} dB, top decile of damaged pixels) | 2 |
| greenhouse | within 15 m of a UNOSAT greenhouse point (any status) | 3 |
| disagree | FAO-UNOSAT damaged but autumn 2025 z > {THR} | none |
| random | any footprint pixel | none |

Thresholds use damaged pixels with valid features; dVV and dS2_NDBI are in physical units (NDBI index units; dB).

### Counts per stratum and governorate

{md(ct)}

Eligible pixels per stratum and governorate (before the 30 m thinning):

{md(av)}

Shortfalls: see the `shortfall` column above (0 means the quota was filled). No rule was loosened.

### Assumptions on UNOSAT coding
- Building points: `Main_Damage_Site_Class_14` (the latest epoch, 2025-10-11 for most points; all {198308:,} points have a value in epoch 14):
  1 = Destroyed, 2 = Severe damage, 3 = Moderate, 4 = Possible damage (taken from `data/README.md`, which inferred these from the 2014 legend). {nb:,} points
  with class 1 or 2 are used. Class codes 6 and 11 were not used. `Damage_Status_14` was not used (meaning not documented).
- Greenhouse points (FAO-PAL-013, 8,872 points, Dec 2024): `Main_Damage_Site_Class_6` is the only status field: 1 = Destroyed (4,578), 2 = Severe (439),
  3 = Moderate (643), 6 = most likely "no visible damage" (3,212, inferred). I used all points within 15 m since both damaged and intact greenhouses
  belong to class 3. In the drawn greenhouse stratum `gh_class` counts are {gcls}. Destroyed greenhouses may look like bare soil or rubble.
  `FieldValidation` is 0 for every point (no field verification).

## 2. `area_sample.gpkg` ({len(area_t)} points, independent sample for accuracy and area estimation)
Simple random sample without replacement of footprint pixels, {N_AREA} points, seed {SEED_AREA}. Nothing but the footprint mask was used: no feature,
model, index, stratum or distance. Fields: `point_id`, `governorate` (per governorate: {', '.join(f'{k} {v}' for k, v in at.items())}), `gov_outside_polygon`,
the same informational feature columns as candidates (descriptive, not used to draw), `near_candidate_30m` (1 if within 30 m of a candidate; geometry only, count
{int(area_t.near_candidate_30m.sum())}) so training can drop leaked neighbours without changing the sample, empty `label` and `note`. No stratum or guess.
`area_sample_features.parquet` has the same feature columns as the candidates file, including embeddings (not requested, but the sample is useless for
accuracy assessment without model inputs; sampling the points was cheap). Label these points blind to model predictions and do not use them for training or tuning.

## 3. Labelling guide
Classes: 0 intact cropland or orchard, 1 cleared or bare soil, 2 rubble / structures / earthworks, 3 greenhouse (intact or damaged). Look at the
point against (a) Sentinel-2 true colour 2025 autumn and 2022 autumn (10 m), (b) a high-resolution basemap, and (c) the time slider if available. Judge
what is on the ground now (late 2025), not what was there before. If you cannot decide, leave `label` empty and say why in `note`.

- **0 Intact:** at 10 m a green or dark-green textured patch, field texture, rows or tree canopy dots, clear field boundaries; NDVI close to its pre-war value
  and similar to neighbouring undamaged fields. High-res: visible crop rows, tree crowns with shadows, irrigation lines. Dry-season fallow with no crop
  is not intact vegetation by itself: use pre-war imagery to decide (see ambiguities).
- **1 Cleared / bare soil:** at 10 m smooth light-brown, tan or pale patches with no texture and no bright white or grey blocks; the field outline from
  before survives. High-res: bare earth, possibly plough marks or tyre tracks, stumps, no heaps or debris. Typical after orchards are bulldozed
  (tree dots from 2022 are gone and the surface is smooth).
- **2 Rubble / structures / earthworks:** at 10 m bright, rough, mixed grey-white-brown texture, often linear (military tracks, berms) or blocky
  (collapsed buildings). High-res: debris piles, broken concrete, walls, building footprints, bulldozed soil ridges and trenches, compounds with
  vehicles, new roads cut across fields. Buildings that are still standing also count as class 2 (structures).
- **3 Greenhouse:** pre-war 2022 imagery shows bright, regular rectangles in parallel rows (white or translucent plastic, sharp edges). High-res: long
  tunnel frames with plastic sheets. Count it as class 3 whether the sheeting is intact or the frame is damaged or partly stripped.

Ambiguous cases:
- **Damaged greenhouse frames** vs rubble vs bare soil: when frames or posts in a regular rectangle are still visible, use 3. When the frames are gone
  but the rectangular footprint is a bare pad, use 1 and write "former greenhouse" in `note`. A rectangle of debris is 2.
- **Bare fallow that was never damaged** vs cleared soil: look at 2022 and 2023 imagery. If it was already bare or ploughed pre-war and shows no change
  (no new tracks, no berms, no lost trees), it is not clear damage, but for the 4-class map it still looks like class 1; label 1 and put "fallow, not
  damaged" in `note`. Do not label it 0, because there is no crop.
- **Tents and shelters on fields:** dense small white or blue rectangles in fields are displacement camps. Count them as class 2 (structures) and note
  "tents". They are bright and fine-grained at 10 m and can look like greenhouses; greenhouses are larger, regular, parallel.
- **Partial damage and mixed pixels:** label the dominant cover within about 10 m of the point. Orchard with some missing trees is 0; mostly cleared is 1.
- **Shadow, smoke and dark burn scars:** dark patches are usually burnt vegetation or ash and look like bare soil; label 1 unless debris is visible.
- **Image date mismatch:** the basemap may be older or newer than autumn 2025. Prefer the Sentinel-2 true colour for the current state and the basemap
  for texture, and note the basemap date in `note` when it matters.
"""
    open(os.path.join(OUT, "README.md"), "w", encoding="utf-8").write(txt)


if __name__ == "__main__":
    main()
