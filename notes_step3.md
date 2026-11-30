# Step 3 feasibility: learning from the 2014 and 2021 recoveries

Written 12 Nov 2026 from runs of `04_recovery_feasibility.py`. All numbers below come from CSVs in `outputs/recovery/` unless marked *interpretation* or *unverified*. Pixel = Landsat 30 m (0.09 ha). Mask = ESA WorldCover v200 classes 10 + 40, at least 50% of the 30 m pixel (16,472 ha; FAO gives 15,053 ha).

## Verdict

**Step 3 as written is not feasible. A narrower version is.**

- **2014: usable, but only for one kind of damage.** Vegetation loss in **Sep–Nov 2014** (orchards and irrigated land that are green at that time of year) separates clearly from placebo years and agrees with UNOSAT's independent 2014 damage polygons. The "missing 2014–15 winter season" signal (Feb–Apr 2015) cannot be told apart from ordinary year-to-year variation.
- **2021: no detectable signal at 30 m.** Flag rates after May 2021 fall inside the range of the placebo years. "Train on 2014, test on 2021" cannot be done.
- So the recovery model can be trained on about **3,500 flagged 2014 pixels (≈315 ha), probably a few hundred independent patches**, mostly tree crops and irrigated land near the eastern side, with spatial block cross-validation inside 2014. It can say which factors went with recovery *in 2014*. It cannot be the primary ranking for 2024–25.

## Collection IDs and scale factors (checked in the EE catalog, not from memory)

| Collection | First image over Gaza | Notes |
|---|---|---|
| `LANDSAT/LC08/C02/T1_L2` | 2013-04-03 | SR = DN × 2.75e-05 − 0.2 (`REFLECTANCE_MULT/ADD_BAND_x`); red SR_B4, NIR SR_B5 |
| `LANDSAT/LE07/C02/T1_L2` | 1999 (to 2023-11) | same scale; red SR_B3, NIR SR_B4; SLC-off since 2003 |
| `LANDSAT/LC09/C02/T1_L2` | 2021-11-20 | same as L8 |
| `LANDSAT/LT05/C02/T1_L2` | to 2011-10-10 | not used |
| `NASA/HLS/HLSL30/v002` | 2013-04-22 | already scaled (float, no ×0.0001 needed in EE); Landsat 8/9 only, so **HLS does not extend the pre-2014 record** |
| `NASA/HLS/HLSS30/v002` | 2015-11-28 | useless for 2014 |

The offset (−0.2) does not cancel in NDVI, so it must be applied. Cloud mask: `QA_PIXEL` bits 0–4 must all be 0.

---

## Q1. Is the 2014 baseline long enough?

**Measured**
- Clear Landsat 8 observations per cropland pixel before 8 Jul 2014: median **40** (p10 35, p90 57), all from Apr 2013 to Jul 2014. There are plenty of observations (two overlapping paths), but they cover **one seasonal cycle**.
- Landsat 7, Jul 2010 – Jul 2014: median **64** clear obs per pixel (p10 57, p90 71), despite SLC-off gaps.
- L7→L8 NDVI offset over the overlap period (Apr 2013 – Jul 2014, n = 1,845 cropland pixels): L7 mean 0.209 and L8 0.256, a difference of 0.047. Fit: `NDVI_L8 = 0.0253 + 1.103·NDVI_L7`, r = 0.95, RMSE after adjustment 0.030 (`l7_l8_calibration.csv`).
- Hindcast test (`baseline_test.csv`): fit on data ending Mar 2014, predict the Apr–Jun 2014 median (pre-conflict, so the true value is known).

| Baseline | median abs. error | p90 | share of pixels with error > 0.1 | trend term p10 / p50 / p90 (NDVI/yr) |
|---|---|---|---|---|
| Harmonic + trend, **L8 only** (Apr 2013 – Mar 2014) | **0.133** | 0.461 | **57%** | −0.11 / +0.08 / +0.42 |
| Harmonic + trend, L7 (adjusted) + L8, Jul 2010 – Mar 2014 | 0.033 | 0.107 | 11.5% | −0.03 / 0.00 / +0.02 |
| Same-season climatology (mean of per-year Apr–Jun medians 2011–13) | 0.033 | 0.107 | 11.6% | – |
| Climatology + spatial reference (subtract strip-wide median) | 0.033 | 0.104 | 11.0% | – |

**Interpretation.** The L8-only harmonic fails: with 12 months of data the trend term absorbs part of the seasonal cycle, and it extrapolates by up to 0.4 NDVI per year. Adding L7 fixes this. A harmonic fitted on L7+L8 is exactly as accurate as a plain same-season climatology. The weather-year shift (strip-wide median anomaly) is small in every window measured (−0.012 to +0.035), so the spatial reference helps little in these years. It costs nothing, though, and protects against a dry or wet year.

**Rejected options**
- *Fitting the seasonal shape on post-recovery years (2017+) and treating 2014–16 as the anomaly.* This is circular. Land that was converted or abandoned after 2014 gets a low "expected" value, so it looks undamaged and "recovered" by construction. Not tested, rejected on design grounds.
- *L8 alone, any model.* One cycle gives no per-pixel estimate of interannual variability, so there is no denominator for a z-score.

**Decision.** Use a **same-season climatology anomaly with a spatial reference** for 2014 and 2021 alike:
`da = median NDVI in window W of year Y − mean over 4 reference years of the per-year median in W − median of that difference over all cropland`, `z = da / max(SD across reference years, 0.05)`.
Reference years for 2014: 2010–2013 (Sep–Nov) and 2011–2014 (Feb–Apr), Landsat 7 adjusted to L8 plus Landsat 8. Use L7 only before 8 Jul 2014: it drifts in orbit after about 2017 and is not needed later. It is simpler than the harmonic, works the same way for conflicts and placebos, and gives the per-pixel SD directly. **Step 1 (Sentinel-2, 2017–2023 harmonic) is not affected.** The course's "linear regression with feature augmentation" requirement is still met there.

## Q2. Is there a detectable signal?

Flag rule: `da < −0.15` **and** `z < −2`, cropland only. Placebos run the identical procedure with the dates shifted to 2019 and 2020 (years with no comparable conflict; short escalations did occur in 2019, see caveats).

**Measured, by window** (`detection.csv`, `distance_profile.csv`, `unosat2014_check.csv`)

| Window | Flagged share of cropland | Same window, placebo 2019 / 2020 | Flag rate inside vs outside UNOSAT 2014 damaged-agriculture polygons (lift) |
|---|---|---|---|
| **Sep–Nov 2014** | **1.91% (3,495 px, 315 ha)** | 0.52% / 0.88% | **6.78% vs 0.70% (lift 9.7)**; placebo lifts 0.77 / 0.79 |
| Feb–Apr 2015 | 2.53% (4,631 px) | 2.83% / 1.49% | 4.91% vs 1.94% (lift 2.5); placebo lifts 1.08 / 1.20 |
| Jun–Aug 2021 | 0.72% (1,323 px) | 0.40% (2019); the 2020 placebo row is missing from `detection.csv` (run stopped early), distance-band values 0.27–0.69% | no UNOSAT agriculture layer for 2021 |
| Feb–Apr 2022 | 3.06% (5,605 px) | 2.83% (2020) / 1.49% (2021) | – |

Threshold sensitivity for Sep–Nov 2014 versus the placebos: at T = 0.10 the rates are 3.53% vs 1.19% / 1.77%; at T = 0.20, 1.06% vs 0.25% / 0.45%. The excess over the placebos holds at every threshold.

**Spatial pattern: flagged share by distance to the land border** (Israel/Egypt; distance computed from WorldCover land outside the Gaza polygon)

| Window | 0–0.5 km | 0.5–1.5 km | 1.5–3 km | > 3 km |
|---|---|---|---|---|
| **Sep–Nov 2014** | 0.47% | **3.42%** | **2.19%** | 0.62% |
| Sep–Nov 2019 (placebo) | 0.33% | 0.60% | 0.50% | 0.55% |
| Sep–Nov 2020 (placebo) | 0.60% | 1.08% | 0.89% | 0.79% |
| Feb–Apr 2015 | 1.60% | 3.53% | 2.60% | 1.83% |
| Feb–Apr 2020 (placebo) | **5.16%** | 2.79% | 2.21% | 2.28% |
| Feb–Apr 2021 (placebo) | 1.78% | 1.63% | 1.34% | 1.37% |
| Jun–Aug 2021 | 0.41% | 0.74% | 0.86% | 0.71% |
| Jun–Aug 2019 (placebo) | 0.21% | 0.39% | 0.46% | 0.44% |
| Jun–Aug 2020 (placebo) | 0.27% | 0.62% | 0.69% | 0.56% |
| Feb–Apr 2022 | 4.33% | 3.72% | 2.44% | 2.34% |

**Recall against UNOSAT.** Only 6.8% of the pixels touching UNOSAT's 2014 damaged-agriculture polygons are flagged. Those polygons are mostly very small (5,593 polygons, median 0.028 ha, total 1,860 ha; most are crater-scale), so 30 m Landsat sees only field-scale loss of green cover.

**Interpretation**
- Sep–Nov 2014 is a real, specific signal. It is 2–4× the placebo rate, has a 9.7× lift inside UNOSAT polygons where placebos show none (0.8), and is concentrated 0.5–3 km from the border, while the placebos are flat. Roughly 1,900–2,600 of the 3,495 flagged pixels are in excess of the placebo rate. Assuming placebo-like false positives, **precision is about 55–75%**, and higher within 0.5–3 km.
- The 0–0.5 km band is *not* elevated in 2014. Land right at the perimeter already had low vegetation in the reference years, so there was little left to lose. Damage there is invisible to an anomaly method.
- Feb–Apr ("missing winter crop") is dominated by noise. Placebo Feb–Apr 2020 flags 5.2% of the 0–0.5 km band, so the perimeter strip shows recurrent winter anomalies in non-conflict years. *Interpretation, unverified here:* plausibly recurrent clearing or spraying along the perimeter, or access-dependent fallowing. Either way it is not conflict-specific.
- 2021 is within placebo range in both windows (Jun–Aug 2021 is 0.1–0.3 points above both placebos; Feb–Apr 2022 lies between them). An 11-day event in May leaves no detectable 30 m vegetation signal above interannual noise with this method.
- **What the 2014 sample contains:** pixels that were green in Sep–Nov (orchards, irrigated vegetables) and lost that greenness. Field crops are essentially absent. Any 2014 recovery model is a model of **tree-crop and irrigated-land recovery**.

## Q3. Sample size and transfer

**Measured** (`units.csv`): Sep–Nov 2014 gives **144 patches of at least 5 px** (2,551 of the 3,495 flagged px; 144 cells of 100 m at least half flagged). The same rule gives 47 patches in the 2019 placebo and 85 in the 2020 placebo. Jun–Aug 2021 gives 61 patches (611 px), against 40 in its 2019 placebo. *(Filled in on 13 Nov from the CSV by the main session; the agent stopped before writing this line.)* 144 is just under the 150-patch floor set at the end of this file, and the placebo counts suggest a third to a half of those patches would be flagged in an ordinary year.

**Decision.** Drop "train 2014 / test 2021". The supportable design is:
- **Spatial block cross-validation within 2014**: 1 km blocks, grouped K-fold (`GroupKFold`) with about 5 folds, plus a 300 m buffer between training and test blocks, or else leave-one-governorate-out (only 5 groups, so the variance will be large; report both).
- 2021 can at most be a **qualitative** mention ("no detectable vegetation-loss signal at 30 m"). Optionally, look at Sentinel-2 at 10 m for 2021 as a stretch goal (not tested here).
- With a few hundred independent patches, use at most 6–8 predictors and simple models. Report confidence intervals from the CV folds, not single numbers.

## Q4. The recovery target

**Measured** (`trajectory_C2014.csv`, `trajectory_C2021.csv`; no `trajectories.png` was produced). Flagged Sep–Nov 2014 pixels, median NDVI relative to unflagged cropland and share within the near-normal band: −0.20 and 4% in Oct 2014; −0.11 and 33% in Jul 2015; −0.11 and 33% in Jul 2016; −0.10 and 35% in Jul 2017; −0.09 and 37% in Jul 2018. Most of the flagged land had not returned four years on. The pixels flagged after May 2021, where detection is at placebo level, follow almost the same curve (−0.18 in Aug 2021, −0.10 and 39% near normal in May 2022, −0.12 and 32% in May 2023). *(Filled in on 13 Nov by the main session.)* *Interpretation:* because noise-level flags show the same persistent shortfall, part of the 2014 "non-recovery" is likely ordinary land-use change (orchard removal, conversion) that any anomaly rule would pick up, not something specific to conflict damage.

**Problems**
- *Censoring.* 2021 follow-up ends at the Oct 2023 war (28 months), and some 2014 pixels never recover.
- *Weeds and regrowth.* NDVI returning does not mean farming resumed.
- *Conversion.* Pixels built over have a low NDVI forever but are a different outcome from "bare".
- *Orchards.* For trees, NDVI coming back within 2 years mostly means the land was replanted with annual crops or became weedy, because a new orchard canopy takes years.

**Decision.** Use a **three-class outcome at 24 months, evaluated in the same season as the damage (Sep–Nov 2016)**:
1. *Recovered:* `da ≥ −0.05` (or within 1 reference SD) in Sep–Nov 2016.
2. *Still low, not built:* the rest, excluding class 3.
3. *Converted:* WorldCover 2021 built-up, or GHSL built-up increasing between the 2015 and 2020 epochs, or NDBI above a threshold in 2016.

Model the main question as a **binary "recovered by 24 months"** (logistic regression and random forest, as in the course), with class 3 reported separately or as a second binary. Keep "months to recovery" only as a descriptive Kaplan–Meier-style curve (share still unrecovered by month). Mention a Cox model as the principled extension; don't implement it. Linear regression on months-to-recovery is dropped: the target is censored and lumpy because of the seasons.

## Q5. Pixel independence and unit of analysis

**Measured**: clustering index (rate at which a flagged pixel's 8 neighbours are flagged, divided by the base rate) is about 11 for every case, conflicts and placebos alike. Flags come in field-sized blocks.

**Decision.** The unit is the **connected damaged patch** (8-connected flagged pixels, at least 5 px = 0.45 ha), with patch-level predictors (means) and a patch-level outcome (majority class). Use 90–100 m cells as a fallback if patches turn out too heterogeneous. Validation uses spatial blocks (Q3), never a random pixel split. Pixel-level training with a random split would leak through near-duplicate neighbours and inflate accuracy.

## Q6. Which predictors exist as of 2014 and 2021?

| Plan predictor | 2014 | 2021 | Source / note |
|---|---|---|---|
| Condition at the time (NDBI/BSI) | yes | yes | Landsat SWIR |
| Condition from Sentinel-1 | **no** (S1 from Oct 2014; Gaza coverage not checked) | yes | Unbalanced between conflicts, so drop it for Step 3 |
| Pre-war productivity (mean peak NDVI, 3 yrs) | yes | yes | L7 (adjusted) + L8 for 2011–14 |
| Crop type tree / field / greenhouse | partial | partial | Tree vs seasonal from L7/L8 phenology (evergreen = high Sep–Nov NDVI). Greenhouses: no pre-2014 map; UNOSAT 2014 has 1,238 damaged-greenhouse points only |
| Distance to wells / water network | **no** | **no** | Today's OSM (139 water features) is neither dated nor complete. No dated well inventory found |
| Groundwater salinity | **no** | **no** | Aquifer-scale reports only |
| Distance to road | weak | weak | OSM is a 2026 snapshot. Use only the main N–S roads (stable since before 2014), or OSM history via ohsome (unverified) |
| Distance to border / restricted area | yes | yes | Static geometry. The OCHA buffer layer is Oct 2023, so use plain distance for 2014 |
| Distance to built-up | yes | yes | GHSL `JRC/GHSL/P2023A/GHS_BUILT_S` epochs 2010/2015/2020 (100 m; confirmed in catalog) |
| Damage severity (z, da) | yes | (no signal) | |
| *New:* UNOSAT crater density in field | yes | no | 7,372 "Field" impact-crater points in 2014 (UNOSAT Update3) |
| *New:* patch size, share of patch flagged | yes | – | |

## Q7. Transfer to 2024–25

*Interpretation.* The 2014 training cases are a few hundred ha of mainly tree and irrigated land, a few months of disruption, concentrated 0.5–3 km from the border. The 2024–25 damage covers more than 85% of 15,000 ha for over two years, and includes long-term restricted zones and heavy disturbance of the soil surface. Applying the 2014 model's predicted probabilities to 2024–25 is extrapolation far outside the training range.

**Decision. The weighted suitability score is the primary ranking. The recovery model is supporting evidence.** Concretely:
- Use the 2014 model to choose and sign the factors (for example, whether pre-war productivity or distance to built-up land went with recovery, and in which direction), with fold-to-fold stability as the measure of confidence.
- Turn importances into weights only if they are stable across CV folds. Otherwise use equal weights plus the ±50% sensitivity analysis already planned.
- Do **not** report "probability of recovery within 2 years" for 2024–25 pixels as a forecast. If the model is applied at all, show it as a relative score next to the suitability map and report where the two agree.

## Problems not on the list

1. **The 2021 WorldCover mask leaves out part of the 2014 cropland.** Of UNOSAT's 7 Jul 2014 Landsat-8 cropland polygons (7,149 ha), only 78% (5,588 ha) falls inside the mask. Of the pixels touching UNOSAT's 2014 damaged-agriculture polygons (4,665 ha after a 15 m buffer), 30% are outside it. Separately, 170 ha were vegetated before 2014 (p90 NDVI ≥ 0.4), are low-NDVI in 2020–21, and are built/bare in WorldCover 2021, all outside the mask. That is about half the size of the whole Sep–Nov 2014 flagged area, and it is exactly the "did not recover / converted" class. **Fix:** for 2014, use the union of the WorldCover mask and land vegetated before the conflict (UNOSAT `Vegetation_L8_20140707` plus a 2011–14 L7/L8 peak NDVI test), minus GHSL 2010/2015 built-up.
2. **Access, not land quality, may drive 2014 recovery.** Recovery near the perimeter depended on access rules. Distance to border will probably dominate feature importance, and it reflects policy, not land suitability. Report the model with and without it.
3. **Perimeter strip noise.** The recurrent winter anomalies at 0–0.5 km in a placebo year mean the Feb–Apr window should not be used for damage there. Treat the 0–0.5 km band as its own stratum, or exclude it.
4. **Sensor mix differs between the conflict and the placebos.** The 2014 reference uses adjusted L7 (RMSE 0.03). The placebos are L8 only. If anything this adds noise to the 2014 case. It does not create the UNOSAT lift.
5. **Placebo years are not perfectly quiet** (short escalations in 2019; border events in 2018–19). The placebo flag rates are therefore an upper bound on pure noise, which is conservative.
6. **Detection measures loss of green cover only.** Damage to bare fallow fields in July–August, or to greenhouses, is invisible. The plan's "damaged farmland" for 2014 really means "farmland that lost vegetation in Sep–Nov 2014".

---

## Revised Step 3 specification

**Name:** "What went with vegetation recovery after the 2014 conflict" (descriptive analysis plus a small model).

1. **Data.** Landsat 7 (adjusted with `NDVI_L8 = 0.0253 + 1.103·NDVI_L7`, before 8 Jul 2014 only) and Landsat 8/9 C2 L2, `QA_PIXEL` bits 0–4 clear, scale 2.75e-05 / −0.2.
2. **Mask.** WorldCover 2021 (10, 40) ∪ pre-2014 vegetated land (UNOSAT 7 Jul 2014 vegetation polygons; L7/L8 2011–14 peak NDVI ≥ 0.4), minus GHSL 2010 built-up.
3. **Baseline.** Same-season climatology from 4 pre-conflict years, plus spatial reference (Q1).
4. **Damage definition.** Sep–Nov 2014 window, `da < −0.15` and `z < −2`. Report T = 0.10 and 0.20 as sensitivity. Stratify by distance band and keep 0–0.5 km separate. Validate with the placebo years (2019, 2020) and with UNOSAT lift. Report precision as `1 − placebo rate / conflict rate`, by band.
5. **Unit.** Connected patch of at least 5 px. Patch-level predictors and outcome.
6. **Outcome.** At 24 months, Sep–Nov 2016: recovered / still low / converted. Main model: binary recovered-vs-not (converted counted as "not", plus a second analysis of converted-vs-rest). Descriptive: share unrecovered by month, from the trajectory CSVs, for 2014 to 2018.
7. **Predictors (as of 2014 only).** Pre-war peak NDVI (2011–14), evergreen vs seasonal phenology, damage severity (da, z), patch size, NDBI/BSI in Sep–Nov 2014, UNOSAT crater density, distance to GHSL-2015 built-up, distance to border (with and without). No wells, salinity, Sentinel-1, or current OSM.
8. **Models.** Logistic regression (standardised, report coefficients with fold intervals) and a random forest (permutation importance, not impurity importance). Baselines: the majority class, and "high pre-war NDVI recovers".
9. **Validation.** Grouped K-fold over 1 km blocks with a 300 m buffer, plus leave-one-governorate-out. Report AUC, F1 and balanced accuracy with fold spread. No 2021 test.
10. **Report.** Detection evidence (placebo table, UNOSAT lift, distance profile), recovery curves, model skill against the baselines, and stable factors. State plainly that the sample is mostly tree and irrigated land in one conflict.

**If the patch count after masking comes out below about 150, or the CV AUC is not clearly above the baseline:** keep Step 3 descriptive (detection, recovery curves, recovery rate by factor group with block-bootstrap intervals) and drop the model claims.

**Strongest complement (recommended regardless).** Learn "recovery" from the current war's own record. Use Sentinel-2 at 10 m: damaged cropland that showed vegetation return during the ceasefire periods (Jan–Mar 2025; from Oct 2025, *dates to verify*), with Step 1's harmonic baseline as the reference. This is the same type of damage, the same sensor and the same landscape as the ranking target, so it addresses the transfer problem directly. It also gives the plan's "reality check" a real outcome variable. The caveat is that regrowth there reflects access as much as land condition.

## Changes to Step 4

- The weighted suitability score is the **primary** ranking. The Step 3 model gives factor selection, signs, and (only if stable across folds) weights.
- Drop "Model-based: predicted probability of recovery within 2 years" as a ranking method. Replace it with "agreement between suitability rank and the 2014-derived factor directions", and, if built, the ceasefire-regrowth check above.
- Remove water access and salinity from anything claimed to be "learned from 2014" (no historical data). They can stay in the suitability score as expert-weighted factors, with the source date stated.
- Keep the 0–0.5 km perimeter band as a separate constraint stratum (its signal is unreliable, and access decides its use).

## What did not run or is unverified

- The UNOSAT check uses dissolved polygons buffered 15 m and simplified 5 m (to fit EE's 10 MB request limit), so recall and lift are approximate.
- The patch count uses `connectedPixelCount(1024)`. It is exact for patches under 1,024 px; none of the flagged patches reached that cap.
- Sentinel-2 10 m for 2021, Landsat 5 for 2010–11, the ceasefire-regrowth analysis and OSM history were not tested.
- The cause of the perimeter winter anomalies in placebo years was not investigated.
- The trajectory reference for 2014 pools all reference-period obs within ±1 calendar month. It is noisier in cloudy winter months.
