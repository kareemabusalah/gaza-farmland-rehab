# Labelling sets

Made by `08_label_candidates.py`. Everything is seeded and reproducible: candidates `numpy.random.default_rng(2025)`, area sample
`numpy.random.default_rng(7)`. All points are 10 m pixel centres on the shared grid (EPSG:32636), inside the FAO-UNOSAT
footprint (union of both classes in layer `Cropland_Damage_NDVI_Gaza_DA_2017_2025_20250728`, July 2025 release). Footprint pixels outside the OCHA governorate polygons
(0 px) take the nearest governorate (flag `gov_outside_polygon`).

**`guess_class` is a stratification heuristic, not a label. Do not train or evaluate anything on it.** The truth goes in `label`
(integer 0-3, or leave empty if you cannot tell) and `note` (text).

## 1. `candidates.gpkg` (800 points, hand labelling and active learning)

Fields: `point_id`, `stratum`, `guess_class`, `governorate`, `gov_outside_polygon`, `fao_damaged` (1 = FAO-UNOSAT damaged cropland),
`z_autumn2025` (Step 1 index), post-war `s2post_NDVI/NDBI/BSI`, `dS2_NDBI` (post minus pre), `s1_VV_2025` (dB), `dVV` (2025 minus 2022, dB),
`bldg_dist_m` (m to nearest UNOSAT building point rated destroyed or severe), `gh_dist_m` (m to nearest greenhouse point),
`gh_class` (greenhouse point class if within 15 m, else 0), then empty `label` (Int64) and `note` (text).
`candidates_features.parquet` has every feature in physical units (reflectance 0-1, indices, dB, index z-score) for each point:
S2 post/pre bands, indices and change (`dS2_*`), S1 2022/2025 VV, VH, angle, scene counts, `dVV`, `dVH`, `VV_minus_VH_2025`, 5x5 neighbourhood
features (`nbr_*`), the four Step 1 windows (`z_`, `n_`, `d_`), and AlphaEarth embeddings `e22_A00..A63` and `e25_A00..A63`
(1100 of 1100 points have both years non-null). Embeddings are sampled with `sampleRegions` at scale 10 at the point; their pixel grid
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
| intact | FAO-UNOSAT non-affected and autumn 2025 index z > -1.31 (observed, n >= 3) | 0 |
| cleared | FAO-UNOSAT damaged, z < -2, and both dS2_NDBI <= 0.0520 and dVV <= -2.72 dB (lowest third of damaged pixels each) | 1 |
| rubble | FAO-UNOSAT damaged and (within 30 m of a UNOSAT building point of class 1 or 2 at the latest epoch, or dVV >= 1.69 dB, top decile of damaged pixels) | 2 |
| greenhouse | within 15 m of a UNOSAT greenhouse point (any status) | 3 |
| disagree | FAO-UNOSAT damaged but autumn 2025 z > -1.31 | none |
| random | any footprint pixel | none |

Thresholds use damaged pixels with valid features; dVV and dS2_NDBI are in physical units (NDBI index units; dB).

### Counts per stratum and governorate

```
governorate  North Gaza  Gaza  Deir Al-Balah  Khan Younis  Rafah  total  wanted  shortfall
stratum                                                                                   
intact               27    27             27           27     26    134     134          0
cleared              27    27             27           27     26    134     134          0
rubble               27    27             27           26     26    133     133          0
greenhouse           27    27             27           26     26    133     133          0
disagree             27    27             27           26     26    133     133          0
random               26    27             20           40     20    133     133          0
all                 161   162            155          172    150    800     800          0
```

Eligible pixels per stratum and governorate (before the 30 m thinning):

```
            North Gaza    Gaza  Deir Al-Balah  Khan Younis   Rafah  total_px
intact            9600   17461          18186        43816   22742    111805
cleared           3308    8905           3691        11348    8966     36218
rubble           85209   89754          55231       131174   49978    411346
greenhouse         987     391           1817         2857    1416      7468
disagree         65312   56504          48856       121476   56799    348947
random          313315  316263         259220       422273  196475   1507546
```

Shortfalls: see the `shortfall` column above (0 means the quota was filled). No rule was loosened.

### Assumptions on UNOSAT coding
- Building points: `Main_Damage_Site_Class_14` (the latest epoch, 2025-10-11 for most points; all 198,308 points have a value in epoch 14):
  1 = Destroyed, 2 = Severe damage, 3 = Moderate, 4 = Possible damage (taken from `data/README.md`, which inferred these from the 2014 legend). 140,580 points
  with class 1 or 2 are used. Class codes 6 and 11 were not used. `Damage_Status_14` was not used (meaning not documented).
- Greenhouse points (FAO-PAL-013, 8,872 points, Dec 2024): `Main_Damage_Site_Class_6` is the only status field: 1 = Destroyed (4,578), 2 = Severe (439),
  3 = Moderate (643), 6 = most likely "no visible damage" (3,212, inferred). I used all points within 15 m since both damaged and intact greenhouses
  belong to class 3. In the drawn greenhouse stratum `gh_class` counts are {1: 85, 6: 34, 3: 11, 2: 3}. Destroyed greenhouses may look like bare soil or rubble.
  `FieldValidation` is 0 for every point (no field verification).

## 2. `area_sample.gpkg` (300 points, independent sample for accuracy and area estimation)
Simple random sample without replacement of footprint pixels, 300 points, seed 7. Nothing but the footprint mask was used: no feature,
model, index, stratum or distance. Fields: `point_id`, `governorate` (per governorate: North Gaza 56, Gaza 55, Deir Al-Balah 62, Khan Younis 77, Rafah 50), `gov_outside_polygon`,
the same informational feature columns as candidates (descriptive, not used to draw), `near_candidate_30m` (1 if within 30 m of a candidate; geometry only, count
3) so training can drop leaked neighbours without changing the sample, empty `label` and `note`. No stratum or guess.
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
