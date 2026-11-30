# Step 3b feasibility: vegetation return during the ceasefires as a recovery outcome

Written 13 Nov 2026 from runs of `06_regrowth_feasibility.py`. Outputs are in `outputs/regrowth/`. Numbers come from those CSVs unless marked *interpretation* or *unverified*. Unit: one Sentinel-2 10 m pixel at the Step 1 sample points (3,000 random cropland pixels, 600 other Gaza pixels, 500 control pixels), with the series extended to 10 Nov 2026.

## Verdict

**Vegetation return during this war's ceasefires can be measured, but it does not work as an outcome for "which damaged land comes back first under rehabilitation".** The direction of the evidence is the opposite of what a farming-recovery outcome needs:

1. **Return is more common where farmers had no access.** Among damaged cropland, 67.5% of not-accessible pixels reached at least 80% of their expected winter greenness in 2025–26, against 46.7% of accessible pixels. The highest rate, 76.3%, is in the 0–0.7 km band along the land border, which lies inside every restricted zone reported for both ceasefires, so this result needs no access proxy. The same ordering holds in all 12 floor and threshold settings tested, and in 5 of 6 crop-type × damage-severity cells.
2. **Return follows the region-wide wet season.** The control fields in Israel show the same Feb–Mar 2026 peak, and a larger one (median residual +0.16 NDVI, against +0.08 for not-accessible and −0.04 for accessible damaged cropland). By summer, all damaged groups fall back to about −0.09 to −0.15.
3. **The feature meant to identify cultivation, summer (irrigated) greenness, does not identify it.** Summer 2026 return is 19.6% on not-accessible land and 9.3% on accessible land, and 30% in the 0–0.7 km band. Absolute summer NDVI ≥ 0.238 occurs at the same rate in both strata (19.5% vs 18.5%).
4. **Ceasefire 1 left no detectable effect.** Outside the 700 m buffer, 46.3% of damaged pixels reached the 80% line in Feb–Apr 2025, against 45.5% in Feb–Apr 2024, when no ceasefire was in force.
5. **A model fits the outcome, but it learns other things.** Under spatial block CV, the random forest and logistic regression reach AUC 0.79–0.81. Most of that skill comes from the previous spring's greenness, which is the same outcome one season earlier. Without those lagged terms, accessible-land AUC is 0.73–0.74 (fold range 0.58–0.81), against 0.69 for governorate alone.

So the outcome has to be named honestly: **"vegetation return", mostly spontaneous winter growth, more frequent on land people had left.** At 10 m with point time series, it cannot be read as "land that farmers brought back". It should **not** set ranking weights. In its current form it should not serve as the after-the-fact check of the ranking either. The notes below give the evidence and a narrower design that is still worth doing.

---

## Q1. Dates and access

**Timeline (sources, with confidence)**

| Period | Dates | What changed on the ground | Source | Confidence |
|---|---|---|---|---|
| Ceasefire 1 | 19 Jan 2025 (11:15) to 18 Mar 2025 | Forces pulled back to a buffer along the perimeter, 700 m wide in most areas according to the agreement annex. Netzarim corridor vacated by 9 Feb. About 376,000 people returned north by late January. Phase 1 nominally ended 1 Mar; aid entry stopped 2 Mar; strikes resumed 18 Mar. | OCHA Humanitarian Situation Updates #257 and #259; AP report on the annex (via GV Wire); UN News Feb 2025 | Dates: high. 700 m: medium. Other summaries say 1 km, and OCHA/UNHCR described the buffer zones as "poorly communicated". |
| Ceasefire 2 | from 10 Oct 2025, nominally still in force in Nov 2026 | Withdrawal to the "Yellow Line": about 53% of the Strip behind it at first. FAO–UNOSAT: 36.8% (5,542 ha) of cropland accessible as of 15 Oct 2025. The line later moved west. OCHA: access-restricted areas 65% of land (June 2026). FAO–UNOSAT: 27% (4,091 ha) of cropland accessible as of 24 Jun 2026, and Rafah 97.2% inaccessible. | OCHA Situation Report No. 65 and Updates #334/#349; OCHA Situation Report 26 Jun 2026; FAO CD7340EN (15 Oct 2025 availability brochure); UN News Aug 2026 and press coverage of the June 2026 update | Start date: high. Oct 2025 shares: high (read from the FAO brochure). June 2026 totals: medium (press reports quoting FAO). Line position: low. Forensic Architecture reports markers up to 940 m further in than the official maps in Nov 2025. |

**GIS layer of the lines:** none found. HDX searches for "yellow line", "withdrawal line", "accessible cropland" and "military controlled" returned nothing relevant. The UNOSAT ArcGIS service that might hold boundaries returned "Could not access any server machines". An OSM Overpass query for mapped military areas could not run (servers at capacity). `data/ocha_access` holds only the Oct 2023 100/300/1000 m buffers.

> **Correction, 15 Nov 2026 (`17_access_check.py`).** `dist_perim` is not a clean distance to the land border. For 591 of the 3,600 on-grid points (304 in Khan Younis) it is the distance to the nearest edge of the Strip including the coast, so some coastal cropland was put in "not accessible". The thresholds in the table below are therefore too small for Khan Younis (3.03 km; 4.75 km with a land-border-only distance), Gaza and Deir al-Balah; `09_suitability.py` uses the corrected distance. **The conclusion does not change and gets stronger:** with strata rebuilt from the corrected distance, veg_return is 36.6% in accessible land (n = 649) against 72.3% in not-accessible land (n = 1,424), where this note reports 46.7% against 67.5%. The 93 points that move into "accessible" (86 in Khan Younis) have a veg_return of 17%. Script 06 and the other numbers in this note have not been rerun.

**Proxy used (stage 5, `access_calibration.csv`).** Within each governorate, I took a distance-to-land-border threshold such that the share of FAO-footprint sample points beyond it equals FAO–UNOSAT's accessible share for 15 Oct 2025. The shares were read from the brochure's governorate bars: North Gaza 16%, Gaza 46%, Deir al-Balah 75%, Khan Younis 33%, Rafah 12%. For June 2026, I applied one Strip-wide scaling of those shares, with Rafah fixed at 2.8%, to reach 27%.

| Governorate | Oct 2025 threshold | Jun 2026 threshold |
|---|---|---|
| North Gaza | 2.78 km | 3.14 km |
| Gaza | 2.08 km | 2.75 km |
| Deir al-Balah | 1.27 km | 2.01 km |
| Khan Younis | 2.60 km | 3.03 km |
| Rafah | 3.07 km | 3.91 km |

The weighted share of the calibration reproduces the Strip total: 36.4% against FAO's 36.8%.

Strata among the 3,000 cropland points:

| Stratum | Definition | Points |
|---|---|---|
| accessible | beyond the June 2026 line + 300 m | 734 |
| lost access 2026 | between the two lines | 44 |
| not accessible | inside the Oct 2025 line − 300 m | 1,639 |
| uncertain | within ±300 m of a line | 582 |

For ceasefire 1, I used the land-border distance directly: inside 700 m, outside 1,000 m, and the band in between left out.

**What the proxy costs.** It assumes the line runs parallel to the land border within a governorate. It ignores salients and the Netzarim corridor, uses each governorate's share and not its geometry, and gets the 2026 westward shift only as a Strip-wide average. Misclassification near the line is likely; the ±300 m exclusion and the proxy-free 0–0.7 km band are the guards against it. **Decision:** keep the proxy for stratification only. Base the central claims on the 0–0.7 km band, which is inside every reported restricted zone. Replace the proxy if FAO–UNOSAT or OCHA release the accessibility polygons; ask UNOSAT, since the 15 Oct 2025 analysis exists as a map.

## Q2. Is there a regrowth signal, and is it farming?

**Measured**

- **The signal is real and large in winter** (`monthly_residual_by_group.png`, `monthly_median_residual.csv`). Damaged cropland has a median residual of about −0.13 to −0.27 through 2024–25. In Feb–Mar 2026 it returns to +0.08 (not accessible) and −0.04 (accessible), then drops again by June. Ceasefire 1 shows a smaller spring spike in all groups. Non-crop grass and bare land stays near 0 throughout.
- **Control area, same season:** median R 1.12 and 83.7% of control fields above the 80% line in winter 2025–26, against 51% and 50% in the springs of 2024 and 2025. *Interpretation:* winter 2025–26 was a strong season regionally (rainfall not checked), so part of the 2026 return in Gaza is weather, not land condition or access.
- **Summer (irrigated) greenness:**

| Measure | Accessible | Not accessible |
|---|---|---|
| Summer 2026 R ≥ 0.8, damaged cropland | 9.3% | 19.6% |
| Absolute summer NDVI ≥ 0.238 (p95 of pre-war non-crop land) | 18.5% | 19.5% |

  Summer return also falls with distance from the border: 30.1% at 0–0.7 km, 8.6% beyond 5 km (`share_by_distance.csv`). There are genuine-looking irrigated cases. Pid 1675 in Deir al-Balah reaches NDVI 0.45–0.55 in Aug–Nov 2026, above its pre-war curve (`trajectories.png`). But they are as common, or more common, where no farming access existed.
- **Persistence (winter return plus later return):** 12.7% accessible, 22.8% not accessible.
- **Matched contrast** (`matched_contrast.csv`, at-risk pixels split by tree vs field × damage-severity tercile): not-accessible return ≥ accessible return in 5 of 6 cells. The exception is severely damaged field crops (0.54 vs 0.56). So the difference is not only the different crop mix: the accessible stratum is 70% WorldCover tree class, the not-accessible stratum 35%.
- **Land covered at summer NDVI < 0.08:** 6.4% accessible vs 5.2% not accessible, against 0.3–0.5% expected pre-war. This is consistent with tents, plastic or structures on some western fields (*interpretation*, unverified on imagery). It is too small to explain the gap.
- **Field-scale spatial regularity** was not tested. It needs image chips or object segmentation, not point series.

**Interpretation.** The point time series cannot separate cultivation from spontaneous regrowth at 10 m. Timing and shape match in both (winter peak); summer greenness and persistence do not discriminate by access. Dense vegetation return on depopulated land near the perimeter is consistent with reports from other conflicts that restricted access lets vegetation regrow (Mariupol abstract in the project references). A plausible reason for lower return on accessible land is heavier use of that land by a very large displaced population. That is unverified here.

**Decision.** Define the outcome as **"vegetation return"** and say plainly that it is mostly spontaneous winter growth. Do not call it recovery, replanting or cultivation.

## Q3. Outcome definition

Ratio used: `R = (mean observed NDVI − 0.12) / (mean expected NDVI − 0.12)` over a window, where the expectation is Step 1's harmonic (fit 2017 to Sep 2023, clamped trend). It is "informative" only if expected − 0.12 ≥ 0.05 and there are at least 3 clear observations. Return means R ≥ 0.8, the 80% of baseline used by Pickell et al. (2016), here measured above bare soil because plain NDVI ratios count bare soil (about 0.1) as 80% of a sparse crop. The 0.12 floor was checked against pre-war summer NDVI on non-crop grass and bare land (p10 0.048, median 0.099). Results are not sensitive to the floor (`sensitivity_floor_return.csv`, floors 0.08–0.15, thresholds 0.7–0.9).

**Candidates compared** (`outcome_candidates.csv`, at-risk pixels):

| Outcome | Accessible | Not accessible | Accessible − not |
|---|---|---|---|
| R ≥ 0.8 winter 2025–26 | 44.7% | 65.6% | −0.21 |
| R ≥ 0.8 summer 2026 | 9.3% | 19.6% | −0.10 |
| Summer NDVI ≥ non-crop p95 | 18.5% | 19.5% | −0.01 |
| Any season (veg_return) | 46.6% | 67.5% | −0.21 |
| Persistent (winter + later) | 12.7% | 22.8% | −0.10 |
| Time-to-event: event by 13 Nov 2026 | 62.4% | 83.8% | −0.21 |

**The outcome rule in normal years** (holdout fit 2017–2021, scored on 2022–23): only 83.2% of cropland pixels pass in winter 2022–23, and 72.0% and 69.8% in summer 2022 and 2023. A "no return" therefore includes about 17% (winter) to 30% (summer) of pixels that would fail in a peaceful year: rotation, fallowing, baseline error.

**Regression to the mean:** of the 112 pixels that the Step 1 index falsely flagged in no-war spring 2022, only 42% passed the next winter. Low pixels in a normal year tend to stay low (fallow), so "damaged → not returned" partly picks up ordinary fallowing.

**Time-to-event:** almost all events fall in Dec–Mar (`time_to_event.csv`). Accessible: 223 events in Dec–Jan and 149 in Feb–Mar, then 0–11 per window. Event timing is the calendar of the rainy season, not a land property. With one season of follow-up, survival analysis adds nothing over a binary outcome.

**Decision.** If the outcome is used at all, use the **binary "veg_return"**: R ≥ 0.8 in winter 2025–26 or summer 2026. Report the persistent and summer-only variants as sensitivities, and drop time-to-event. Counts by class among at-risk pixels (`outcome_counts.csv`; patches are points within 60 m, i.e. the same field):

| Stratum | No return | Winter-only return | Summer return | Not observable |
|---|---|---|---|---|
| accessible | 342 (325 patches, 100 blocks of 1 km) | 247 (232, 76) | 53 (53, 41) | 2 |
| not accessible | 455 (438, 150) | 721 (676, 166) | 222 (215, 97) | 0 |
| lost access 2026 | 17 | 21 | 2 | 0 |
| uncertain | 232 | 215 | 61 | 4 |

Sample points are about 235 m apart, so almost every point is its own field (2,413 patches among 2,595 at-risk points). The effective sample is limited by blocks, not points: 119 blocks for the accessible model.

## Q4. Who is at risk

`atrisk_definitions.csv`, 3,000 cropland points:

| | Step 1 index damaged | Index not damaged |
|---|---|---|
| FAO damaged (28 Jul 2025) | 1,499 | 389 |
| FAO not damaged | 131 | 103 |
| Outside FAO footprint | 576 | 302 |

The index rule is z < −1.31 in autumn 2024, spring 2025 or summer 2025, all before the October ceasefire. 878 WorldCover cropland points fall outside FAO's footprint.

`atrisk_comparison.csv`: the access contrast is the same under every definition. veg_return accessible vs not accessible:

| Definition | Accessible | Not accessible |
|---|---|---|
| FAO only | 46.0% | 67.3% |
| Index only | 44.0% | 61.7% |
| Union | 46.7% | 67.5% |
| Both | 41.6% | 59.0% |

**Decision.** Use the **union** (2,595 at-risk points) for the analysis and keep FAO status as a covariate. FAO is independent of our NDVI processing, which limits the regression-to-the-mean problem in Q3. The index adds field crops that FAO's footprint misses. The result does not depend on this choice.

## Q5. Confounding: would a model mostly learn "where people were allowed to be"?

**Measured** (`access_test.csv`, all at-risk pixels; AUC of a single variable, no fitting). An AUC below 0.5 means return rises as the value falls.

| Variable | veg_return | summer_return |
|---|---|---|
| Distance to land border | 0.393 (0.61 reversed) | 0.377 (0.62 reversed) |
| Proxy distance to the access line | 0.382 | 0.377 |
| Access stratum | 0.418 | 0.428 |

By band, veg_return falls from 76.3% (0–0.7 km) to 59.7%, 58.6%, 49.5% and 46.5% (> 5 km). By governorate and stratum (`share_by_governorate.csv`), accessible North Gaza has 13.8% return (n = 65) while accessible Khan Younis has 74.3% (n = 167). Governorate alone has CV AUC 0.69 within accessible land.

**Interpretation.**
- The model does not learn "where people were allowed to be". It learns roughly the reverse: where people were *not*, and which governorate and previous-season greenness a pixel has.
- Distance to the perimeter explains a modest share on its own (reversed AUC about 0.61).
- None of displacement density, water, fuel or input supply can be measured per pixel for 2025–26 with the layers available. The OSM water layer is a 2026 snapshot with 139 features. Ceasefire season *can* be handled: ceasefire 1 fell after the winter planting window and ceasefire 2 at its start, so compare within one season and do not pool them.
- What a model fitted to this outcome can claim: "these pre-ceasefire land properties went with winter vegetation return in 2025–26". It cannot claim "land with these properties recovers faster when farmed", because farming is not what the outcome measures.

## Q6. Predictors and first model

**Predictors**, all measured before 10 Oct 2025:
- harmonic expectation: annual mean, summer mean, annual amplitude, fit RMSE as a rotation/instability measure;
- WorldCover tree class;
- departure index for autumn 2024, spring 2025 and summer 2025;
- S2 NDBI and BSI change (Jun–Sep 2025 vs Jun–Sep 2022–23);
- S1 VV and VH change, descending orbit 94, 3×3 focal median, same months;
- distance to and count within 200 m of UNOSAT-damaged buildings (classes 1–3, any epoch to 11 Oct 2025);
- distance to OSM primary/secondary/tertiary roads;
- distance to the land border (or to the proxy line within accessible land);
- FAO damaged flag;
- governorate dummies.

**Validation.** GroupKFold over 1 km blocks (5 folds). Logistic regression (standardised, balanced class weights) and random forest (500 trees, min leaf 5, balanced). Permutation importance is AUC drop on the test fold. Baselines are univariate logistic regressions and the majority class.

| Population, outcome | n (blocks), base rate | Logistic AUC | Random forest AUC | Best baseline AUC |
|---|---|---|---|---|
| Accessible, veg_return | 642 (119), 0.467 | 0.806 ± 0.085 | 0.794 ± 0.081 | governorate 0.693 ± 0.079; severity 0.673; productivity 0.636; distance 0.527 |
| Accessible, veg_return, no lagged greenness | 642 (119), 0.467 | 0.733 ± 0.089 (0.58–0.79) | 0.741 ± 0.082 (0.61–0.81) | governorate 0.693 |
| Accessible, summer_return | 571 (115), 0.093 | 0.750 ± 0.045 | 0.795 ± 0.082 | severity 0.797 ± 0.043 |
| All strata, veg_return | 2,080 (337), 0.609 | 0.811 ± 0.040 | 0.813 ± 0.024 | severity 0.719; productivity 0.667; distance 0.623; governorate 0.600 |

Files: `model_skill_*.csv`, `importance_summary_*.csv`, `coef_summary_*.csv`, `model_skill.png`, `importance.png`.

**Importance and signs.**
- Random-forest permutation importance is dominated by **z_spring2025** in every veg_return model (mean AUC drop about 0.11, every fold), and by z_summer2025 for summer return.
- These are the same greenness one season earlier, so the model mostly says "green last year, green this year".
- Without them (no-lag model), the top features are the Khan Younis dummy, damaged-building count, z_autumn2024 and distance to the line. All have small drops (0.01–0.04), and the Khan Younis dummy's sign range crosses zero.
- Logistic signs stable across all 5 folds in the accessible no-lag model:
  - more return with higher pre-war mean NDVI and FAO-damaged status;
  - less return with higher pre-war summer NDVI (orchard/irrigated pixels), larger amplitude, rising BSI, rising VV backscatter, and greater distance into the accessible area.
- d_ndbi, d_vh and dist_road flip sign across folds.
- *Interpretation:* "rising VV and BSI → less return" fits rubble or earthworks suppressing growth. That is the one land-condition signal that looks consistent, and it belongs in Step 2 (condition classes) rather than as a learned weight.

**Decision.** The model skill is real but mostly persistence and geography. Without lagged greenness, land-condition predictors add about 0.04–0.05 AUC over governorate alone, with overlapping fold ranges. That is not enough to support learned weights.

## Q7. Does it give Step 4 anything?

- **(a) Direction and weight of ranking factors: no.** The outcome is mostly spontaneous vegetation and is negatively related to access. Weights learned from it would reward land that greens without people. The one stable condition signal (rubble/earthwork proxies → less greening) supports a direction that Step 2 already encodes.
- **(b) After-the-fact validation ("did top-ranked cells come back?"): not as built.** A cell that greened in winter 2026 did not necessarily come back as farmland, and near the perimeter it most likely did not. A narrower validation is defensible (spec item 9 below): **observed cultivation in accessible land**, labelled by eye on high-resolution or Sentinel-2 RGB imagery (rows, field edges, irrigation patterns) for a stratified few hundred points, compared with the ranking. That is a reality check on a small labelled set, not a learned outcome.
- **(c) A use that does hold:** "greens readily after rain" is a **land-condition feature**. It indicates the soil surface is not sealed by rubble or structures. It can go into Step 2/4 as an input, not as an outcome. Example: winter 2025–26 R, alongside NDBI/BSI and S1 change.

## Problems not on the list

1. **Outcome measured partly before access was decided.** Forces withdrew on 10–13 Oct 2025, but the line then moved west (36.8% → 27% of cropland accessible). Pixels in the "lost access 2026" band (n = 40) were accessible during planting and not at harvest. The ±300 m exclusion removes 512 at-risk points, about 20%.
2. **Strong weather year.** The control area's 2026 winter residual (+0.16) is the largest in the record shown. An outcome measured in one season mixes land condition with that year's rain. A second post-ceasefire winter (2026–27) would help; it is not available until about April 2027.
3. **Composition differs between strata.** The accessible stratum is 70% WorldCover tree class (orchards in central and western Gaza) and more severely departed (median z_min −3.47 vs −2.41). Cleared orchards cannot regrow canopy within one year, so a tree/field split is needed in any analysis.
4. **Land occupied by shelters.** 6.4% of accessible damaged cropland has summer NDVI below bare soil (< 0.08), against 0.3% expected. *Unverified on imagery:* plastic, tents or structures. This land would read as "no return" for reasons unrelated to its farming potential.
5. **Outcome rule noise.** 17–30% of cropland fails the rule in a normal year (Q3). Any "no return" class includes these pixels.
6. **Ceasefire 1 is too short and too late in the season** to test cultivation: 2 months, after the winter planting window, with aid entry stopped from 2 Mar. Its inside-buffer vs outside contrast mirrors the no-ceasefire spring of 2024 (51.6/46.3% vs 58.7/45.5%).
7. **The OSM roads layer is a 2026 snapshot** (stated in `data/README.md`). The road-distance coefficient flips sign across folds anyway.

---

## Specification for the project (if this step is kept)

**Name:** "Vegetation return on damaged cropland during the October 2025 ceasefire: a descriptive analysis". Descriptive, with one small model; not a recovery model.

1. **Population.** Pre-war cropland (WorldCover 10 + 40, or the FAO–UNOSAT footprint when used in Step 1) damaged before 10 Oct 2025: FAO–UNOSAT damaged on 28 Jul 2025, **or** Step 1 index < −1.31 in autumn 2024, spring 2025 or summer 2025. Sample: the Step 1 points (2,595 at risk).
2. **Access strata.** Accessible / not accessible / uncertain from the calibrated distance proxy (Oct 2025 and Jun 2026 FAO–UNOSAT shares), plus the proxy-free 0–0.7 km band as a negative control. State the proxy and its cost. Replace it with official polygons if they are released.
3. **Outcome.** veg_return = R ≥ 0.8 in Dec 2025–Apr 2026 or Jun–Sep 2026, with R = (obs − 0.12)/(expected − 0.12) against the Step 1 harmonic. Sensitivities: winter-only, summer-only, persistent; floor 0.08–0.15; threshold 0.7–0.9. **Name it "vegetation return", never "recovery" or "replanting".**
4. **Comparison groups reported with it.**
   - The control fields' same-season R, to show the weather year.
   - Non-crop land.
   - The same rule in no-war 2022–23 (83% winter pass rate).
   - Feb–Apr 2024 as a no-ceasefire reference for ceasefire 1.
5. **Main figures.** Monthly median residual by group; return share by distance band and by governorate × stratum; example trajectories by class.
6. **Model (secondary).**
   - Logistic regression and random forest on accessible at-risk pixels, GroupKFold over 1 km blocks.
   - Report runs with and without the lagged-greenness terms (z_spring2025, z_summer2025).
   - Baselines: majority, governorate, distance, productivity, severity.
   - Report AUC and balanced accuracy with fold spread, permutation importance with fold range, and logistic signs with the number of folds agreeing.
7. **What to claim.** "In 2025–26, winter vegetation returned on X% of damaged cropland. It was more frequent on land that was not accessible and near the perimeter, and it followed a region-wide wet-season peak. Pixels with signs of rubble or earthworks (rising VV backscatter and BSI) greened less."
8. **Limitations to state.**
   - Cultivation and spontaneous growth cannot be separated at 10 m from point time series.
   - Access lines are a calibrated proxy.
   - One season of follow-up, in an unusually green year.
   - Displacement, water and fuel are unmeasured.
   - 17–30% of pixels fail the rule in a normal year.
   - Possible shelters on fields.
   - Sample n is limited by blocks: 119 blocks in the accessible model.
9. **Optional cultivation check (the useful version).**
   - Label about 300 accessible at-risk points as cultivated / not cultivated, stratified by veg_return class and governorate.
   - Label them by eye on Sentinel-2 RGB time-lapse plus any free high-resolution basemap for winter and summer 2026: row structure, field edges, irrigation, plastic mulch.
   - Report how many veg_return pixels were cultivated. That gives the precision of "vegetation return" as a cultivation proxy, and a small labelled set for checking the Step 4 ranking.
   - Not done here.

## How Step 4 should use this

- **Do not** use this outcome to set or weight ranking factors, and do not use it as "predicted recovery".
- **Do** report it as context: land greens readily where people are absent, so vegetation return is not evidence of rehabilitation.
- **Use** winter green-up (R in winter 2025–26) and the S1/BSI change as *condition inputs* (an unsealed soil surface), alongside Step 2's classes.
- **Validate** the ranking only against the labelled cultivation set (spec item 9) if it is built. Otherwise state that no outcome from the current war validates the ranking.
- This leaves the Step 3 conclusion unchanged: the weighted suitability score is the primary ranking, factor directions come from literature and the 2014 analysis, and the ±50% weight sensitivity analysis carries the robustness argument.

## What did not run or is unverified

- No GIS layer of the access lines. The proxy was not checked against any map. The June 2026 per-governorate shares are an assumed Strip-wide scaling except for Rafah.
- Spatial regularity and field-shape features were not tested. Image chips were not inspected, so the "shelter" and "irrigated" readings of individual trajectories are unverified.
- Rainfall for winter 2025–26 was not checked. The "strong season" reading rests on the control area only.
- Permutation importance uses 10 repeats per fold. With 5 folds, small importances (< 0.01) are within noise.
- The patch definition (points within 60 m) is a sample-based stand-in. Field polygons were not used.
- No buffer between CV training and test blocks. Points are about 235 m apart, so leakage across 1 km block edges is possible but small.

## Sources for dates and access

- OCHA, Humanitarian Situation Update #257 (ceasefire 19 Jan 2025): https://www.ochaopt.org/content/humanitarian-situation-update-257-gaza-strip
- OCHA, Humanitarian Situation Update #259 (returns north, Netzarim roads): https://www.ochaopt.org/content/humanitarian-situation-update-259-gaza-strip
- OCHA, phase-one response report (Netzarim withdrawal 9 Feb 2025): https://www.ochaopt.org/content/report-humanitarian-response-un-and-humanitarian-partners-during-phase-one-ceasefire
- GV Wire / AP, "How the Israel-Hamas ceasefire deal will unfold" (700 m buffer per the annex): https://gvwire.com/2025/01/23/how-the-israel-hamas-ceasefire-deal-will-unfold-and-why-it-is-so-precarious
- OCHA, Gaza Humanitarian Response Situation Report No. 65 (ceasefire from 10 Oct 2025): https://www.ochaopt.org/content/gaza-humanitarian-response-situation-report-no-65
- OCHA, Humanitarian Situation Updates #334 and #349 (withdrawal, more than 50% behind the Yellow Line): https://www.ochaopt.org/content/humanitarian-situation-update-334-gaza-strip ; https://www.ochaopt.org/content/humanitarian-situation-update-349-gaza-strip
- OCHA, Humanitarian Situation Report, 26 June 2026 (65% access-restricted): https://www.ochaopt.org/content/humanitarian-situation-report-26-june-2026
- FAO–UNITAR/UNOSAT, "Agricultural land and related facilities availability in the Gaza Strip as of 15 October 2025" (CD7340EN; governorate shares used for calibration): https://www.un.org/unispal/wp-content/uploads/2025/11/cd7340en.pdf
- UN News, Aug 2026, and press reports on the 24 Jun 2026 update (27% accessible; Rafah 97.2% inaccessible): https://news.un.org/en/story/2026/08/1168160 ; https://farming.co.uk/news/-gaza-strip-only-3-precent-of-gazas-cropland-remains-accessible-and-undamaged-new-assessment-finds
- Al Jazeera, 12 Oct 2026, maps of the Yellow Line's movement (citing OCHA): https://aljazeera.com/news/2026/10/12/maps-show-how-israels-yellow-line-keeps-squeezing-palestinians-in-gaza
- Forensic Architecture finding on markers beyond official maps, as reported in secondary sources (not read in the original). Treat it as unverified.
