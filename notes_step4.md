# Step 4 notes: weighted rehabilitation suitability score

Script: `09_suitability.py`. Outputs: `outputs/suitability/`. Written 13 Nov 2026. Section 9.5 of the plan applies: this weighted score is the only ranking, and the weights come from literature and stated reasoning, not from a model. Numbers come from `run_meta.json` and the CSVs unless marked *judgment* or *unverified*.

## Results, current run: Step 2 classifier as the condition input (added 15 Nov 2026)

`outputs/suitability/` now holds the run with `--condition outputs\classify\condition.tif` (3-class random forest plus FAO greenhouse points, `notes_step2.md`). Everything from the next heading down describes the earlier proxy run, whose files are kept in `outputs/suitability_proxy/`. The method (sections 1 to 5) is unchanged; only the condition criterion and the two class-based strata differ.

| Stratum | ha (classifier) | ha (proxy) |
|---|---|---|
| ranked | 8,374 (12,082 blocks) | 11,999 |
| clearance first | 4,383 | 717 |
| greenhouse (rebuild) | 0.3 | 41 |
| excluded: OCHA 300 m band | 740 | 740 |
| not damaged | 413 | 413 |

| Governorate | ranked ha | clearance-first ha | mean score | top-decile ha | top-decile ha in all 9 weight settings | top-decile ha accessible (Jun 2026 proxy) |
|---|---|---|---|---|---|---|
| Deir Al-Balah | 1,471 | 847 | 0.650 | 289 | 198 | 212 |
| North Gaza | 1,868 | 842 | 0.635 | 218 | 67 | 5 |
| Gaza | 1,754 | 952 | 0.630 | 201 | 84 | 56 |
| Khan Younis | 2,120 | 1,381 | 0.566 | 111 | 49 | 63 |
| Rafah | 1,160 | 360 | 0.530 | 20 | 6 | 0 |
| **Strip** | **8,374** | **4,383** | **0.601** | **837** | **404** | **335** |

- Top decile: 1,064 blocks, 837 ha. 404 ha (48%) is top decile under all 9 weight settings; use 404 ha as the low figure and 837 ha as the high figure wherever the text below says 661 and 1,199.
- Against the proxy run: 647 ha of the old 1,199 ha top decile is still top decile (54%); Spearman of scores on blocks ranked in both runs is 0.84 (`outputs/classify/suitability_change.txt`). The governorate order is unchanged.
- Weight sensitivity (`sensitivity.csv`): Spearman 0.960 to 0.986; 71 to 93% of top-decile area retained; productivity x0.5 is still the most sensitive setting (71%). Alternatives: equal weights 0.976 / 86%; pre-war peak 0.959 / 75%; OSM water at 0.15 0.912 / 55%; excluding the whole 1 km band keeps 72%.
- Access split (proxy, see section 6): 335 ha (40%) of the top decile is beyond the calibrated June 2026 line, against 21% of all ranked land. 158 ha of the top decile is in the OCHA 300 to 1000 m band.
- Re-run 16 Nov after the spring-feature test (not adopted, `notes_step2.md`): `score.tif` is byte-identical, so every number in this section stands. A ranking built on the spring variant is kept in `outputs/suitability_spring/` for reference (ranked 8,393 ha, clearance first 4,364 ha, top decile 839 ha, robust core 401 ha).
- The greenhouse stratum is empty because class 3 now covers only 33 ha (pixels within 15 m of a non-destroyed FAO greenhouse point), which almost never fills half a block.

**Why "clearance first" rose from 717 to 4,383 ha (`18_clearance_check.py`, `outputs/suitability/clearance_check.txt`).** The proxy undercounted; the classifier figure is not an artefact of the 50% rule.

- The classifier maps 5,674 ha of the footprint as rubble/structures, and the design-based area estimate from the labelled sample is 5,901 ± 586 ha, so the mapped class-2 area is not inflated relative to the labels.
- Class 2 agrees with an independent source. 69% of class-2 pixels are within 50 m of a UNOSAT destroyed/severe building point, against 27% of cleared/bare and 18% of intact pixels. 84% of the 1,899 ha of footprint within 20 m of such a point is mapped class 2.
- The proxy needed half a block to lie within 20 m of a building point. Points mark building centres, not the extent of debris, roads or earthworks, so that rule caught only the densest clusters.
- The threshold is a judgment. Class-2 share of the block at least 50 / 60 / 70 / 80 / 90% gives 4,383 / 3,669 / 3,007 / 2,336 / 1,715 ha of clearance first. 50% is kept because every other stratum uses a majority rule; report the range.
- Caveat: class 2 lumps rubble with standing buildings, roads and earthworks, and cleared-vs-rubble is the classifier's main error (26 of 37 errors on the consensus sample). Some clearance-first land is built-up land that was never going to be farmed, not debris on fields. Either way it does not belong in the "rank now" pool.

## Results (measured, proxy-condition run; files now in `outputs/suitability_proxy/`)

Files: `score.tif`, `crit_*.tif` (one per criterion), `strata.tif`, `top_decile.tif`, `robust_top_decile_count.tif`, `blocks_ranked.csv` (one row per ranked block), `ranking_by_governorate.csv`, `top_decile_ha.csv`, `sensitivity.csv`, `criteria_summary.csv`, `criteria_spearman.csv`, `run_meta.json`, plots `maps.png`, `sensitivity.png`, `criteria_hist.png`. Also `harmonic_coef.tif` (Step 1 coefficients x 1e4, EE download).

**Strata (ha of FAO-UNOSAT footprint inside 1 ha blocks with at least 25% footprint; footprint 15,075 ha):**

| Stratum | ha | blocks |
|---|---|---|
| ranked | 11,999 | 19,195 |
| clearance first | 717 | 1,668 |
| greenhouse (rebuild) | 41 | 95 |
| excluded: OCHA 300 m band | 740 | 1,032 |
| not damaged | 413 | 719 |
| in small edge blocks (< 25 px footprint), not assessed | 1,165 | – |

**By governorate (ranked by mean block score):**

| Governorate | ranked ha | mean score | top-decile ha | share of its ranked land in Strip top decile | top-decile ha in all 9 weight settings | top-decile ha accessible (Jun 2026 proxy) |
|---|---|---|---|---|---|---|
| Deir Al-Balah | 2,253 | 0.634 | 526 | 23% | 362 | 386 |
| North Gaza | 2,495 | 0.595 | 281 | 11% | 120 | 5 |
| Gaza | 2,551 | 0.591 | 219 | 9% | 105 | 49 |
| Khan Younis | 3,249 | 0.528 | 141 | 4% | 59 | 85 |
| Rafah | 1,451 | 0.494 | 32 | 2% | 16 | 0 |
| **Strip** | **11,999** | **0.568** | **1,199** | 10% | **661** | **524** |

- Top decile = the highest-scoring blocks that together hold 10% of ranked area: 1,623 blocks, 1,199 ha, score ≥ about 0.70 (Strip median 0.57).
- The top decile differs from the rest mainly on vegetation remaining (0.41 vs 0.16) and productivity (0.63 vs 0.39), then condition (0.93 vs 0.74) and road (0.94 vs 0.81).
- The top blocks in North Gaza are productive land with little vegetation left (productivity 0.79, vegetation remaining 0.15). Those in Khan Younis are the reverse (0.46, 0.62). Same score, different land.
- **Access split (unverified proxy):** 44% (524 ha) of the top decile lies beyond the calibrated Jun 2026 line, against 27% of all ranked land. 74% of that accessible top-decile area is in Deir al-Balah. 198 ha (16%) of the top decile lies in the OCHA 300–1000 m band.
- **Weight sensitivity:** across the 8 one-at-a-time ±50% settings, Spearman with the baseline is 0.968–0.990, and 77–93% of the top-decile area stays in the top decile. 661 ha (55%) of the top decile is top decile in all 9 settings. That is the most defensible set.

---

## 1. Unit of analysis: 1 ha blocks, not pixels

- **Decision.** Score 10 x 10 px blocks (100 m, 1 ha) aligned to the shared grid. A block is kept if at least 25 px (0.25 ha) of it lies in the FAO-UNOSAT footprint. Each criterion is the block mean over valid footprint pixels. `score.tif` paints the block score back onto the footprint pixels of the 10 m grid, so it overlays every other raster.
- **Why.**
  1. The decision is made per field, not per pixel. 74% of Gaza holdings are under 1 ha (Yin et al. 2025, citing PCBS), so 1 ha is about field size. The plan already offers "100 m grid cell".
  2. At 10 m the inputs are noisy per pixel: S1 speckle after a 3x3 median, mixed pixels at field edges, and z values from 10-20 observations. Block means smooth that noise.
  3. Pixels are strongly autocorrelated (Step 3 clustering index about 11). A top decile of 1.5 M correlated pixels would make the stability figures look more precise than the information behind them.
- **Cost.** A block can straddle two fields. Real field polygons would be better (none exist; the FAO layers are dissolved). Block-level hectares count footprint pixels only, so the ha figures are cropland ha.

## 2. Population and strata

Order of assignment (a later rule overrides an earlier one):

| Stratum | Rule (proxy run) | With a Step 2 condition raster |
|---|---|---|
| not damaged | under 50% of the block's footprint pixels are damaged (FAO-UNOSAT damaged on 28 Jul 2025 **or** autumn 2025 index < -1.31) | same |
| greenhouse (rebuild) | at least 50% of footprint pixels within 25 m of a UNOSAT greenhouse point (Dec 2024, any status) | at least 50% class 3 |
| clearance first | at least 50% of footprint pixels within 20 m of a UNOSAT building point rated destroyed or severe (11 Oct 2025 epoch) | at least 50% class 2 |
| excluded: OCHA 300 m band | at least 50% of footprint pixels inside the OCHA Oct 2023 300 m restricted band | same |
| **ranked** | everything else | same |

- **Damaged = union of FAO-UNOSAT and the Step 1 index** (as in `notes_regrowth.md` Q4). FAO is independent of our NDVI processing. The index adds field crops that FAO may miss. Ranking intact land for "rehabilitation" would be meaningless.
- **Clearance first and greenhouses are not scored against open land.** The plan's Step 4 says class 2 is "ranked separately"; greenhouses need structures rebuilt, a different intervention. Their NDVI is also inverted (Step 1, decision 2), so the productivity criterion would score them wrongly. The tables report their hectares by governorate. *Judgment:* the 20 m and 25 m buffers stand in for a collapsed farm building with its debris and for one greenhouse (typically 0.1-0.2 ha). The 50% majority rule matches the class-raster rule. My first version flagged a block for any building point inside it. That put 5,483 ha into "clearance first" in a test run, because one destroyed farmhouse in a 1 ha field does not make the field unfarmable. I rejected it for that reason.
- **The 300 m band is the only hard constraint.** It was a no-go zone before the war, and Step 1 detection there is unreliable (notes_step3 "perimeter strip"). The plan assumes access is restored (plan section 7); "restored" is read as the pre-war status quo. The 300-1000 m band and the current access proxy are reported as splits, not exclusions (section 6).

## 3. Criteria

All are scaled to 0-1 (1 = more suitable) with a clipped linear ramp. Fixed physical anchors are used where a natural reference exists; otherwise footprint percentiles (written to `run_meta.json` -> `anchors`). One raster per criterion: `crit_<name>.tif`.

| Criterion | Direction | Measure and scaling | Source and date |
|---|---|---|---|
| **condition** (land surface open, not rubble) | higher = more open soil | **Proxy until Step 2 exists:** per pixel, 0.5 × ramp(dVV, p95 of rises among damaged pixels = 4.42 dB → 0; ≤ 0 dB → 1) + 0.5 × ramp(distance to nearest destroyed/severe UNOSAT building point, 0 m → 0, ≥ 100 m → 1). **With `--condition`:** per pixel class score 0 intact = 1, 1 cleared = 1, 3 greenhouse = 0.5, 2 rubble/structures = 0; then block mean. | S1 orbit 160, Sep–Nov 2025 minus Sep–Nov 2022 (`07_features`). UNOSAT CDA epoch 14 (11 Oct 2025). |
| **productivity** (pre-war) | higher = more productive | Mean of the Step 1 harmonic expectation over Oct 2022 – Sep 2023 (the last pre-war year, clamped trend). This is integrated greenness, a standard productivity proxy. Ramp between footprint p5 0.203 and p95 0.637. | Step 1 coefficients, S2 2017 – Sep 2023, downloaded here (`harmonic_coef.tif`). |
| **veg_remaining** | higher = more vegetation left | R = (observed − 0.12) / (expected − 0.12) in Oct–Nov 2025, clipped to 0–1. Observed = expected + Step 1 mean residual `d`. Same ratio and floor as notes_regrowth (Pickell et al. 2016 80% logic, above bare soil). Only where expected − 0.12 ≥ 0.05 (88% of footprint pixels). 124 blocks with no informative pixel take the median. | Step 1 `index_autumn2025.tif` band d, plus the harmonic expectation. |
| **road** | nearer = better | Distance to nearest OSM primary, secondary, tertiary or unclassified road (with links). Ramp ≤ 100 m → 1, ≥ 1,000 m → 0 (*judgment*: a field next to a road vs a long haul for inputs and produce; tracks and residential streets are everywhere and do not separate anything). | OSM, Overpass 12 Nov 2026. |

**Why these anchors.**
- A fixed physical anchor where one exists: 0 dB change, 0 m distance, the bare-soil NDVI floor. Footprint percentiles where none exists: productivity, and the upper end of dVV. That keeps one outlier from compressing the rest.
- Percentile *ranks* for every criterion were rejected. They make every criterion uniform and erase real magnitude differences. For example, a block 150 m from a road and one 900 m away would be no further apart than any two adjacent ranks.

**Why vegetation remaining, not the departure index z, as the damage criterion.** z divides by each pixel's pre-war spread. Rotating field crops have wide spreads, so a large NDVI loss gives them a small z (Step 1, decision 2). R asks the agronomic question directly: how much of the expected cover is still standing. Its direction (less damage = faster rehabilitation) is supported by two sources:
- the Kyiv dNBR/dNDVI study (Udovychenko & Petrovskyi 2025: weak and moderate damage recovers quickly, severe damage needs active remediation; regional journal, not confirmed as the study the plan meant);
- Yin et al. (2025): a destroyed olive or citrus orchard takes 5–7 years to bear again.

**Pre-war peak instead of mean** is reported as a sensitivity: Spearman 0.962, top-decile retention 0.78. The peak would favour irrigated winter vegetables over evergreen orchards. Productivity mean and peak correlate at 0.85.

**Correlation between criteria** (`criteria_spearman.csv`, ranked blocks): all |ρ| ≤ 0.10 except condition × vegetation remaining at 0.30. Both partly measure the same thing: land near destroyed buildings lost more vegetation. That pair double-counts a little.

### Criteria considered and left out

| Candidate | Decision | Reason |
|---|---|---|
| Water access (OSM wells etc.) | **Not in the baseline.** Computed as `crit_water_osm.tif` and tested as an alternative scenario | OSM has 49 water wells and 63 water points in total for the Strip (2026 snapshot). Gaza agriculture draws on thousands of private wells (no public inventory found; the number is *unverified*). Distance to an OSM well measures where OSM volunteers mapped, not water. The alternative scenario shows how much damage including it would do (section 5). Plan section 7: "leave out any factor you can't source". |
| Groundwater salinity | Not included | No spatial layer (references_found 4). Pre-war productivity partly reflects it. |
| Nearby population (WorldPop) | Not included | The 2020 distribution no longer describes where people are after mass displacement. The direction is also ambiguous: food need and labour versus building pressure and shelters on fields (notes_regrowth problem 4). |
| Slope (DEM) | Not included | Gaza is a coastal plain. Slope at 30 m is mostly below a few percent, and its variation is dune relief and DEM noise; it does not limit farming. *Judgment, not computed.* |
| Soil (SoilGrids 250 m) | Not included | At 250 m one cell covers 6 blocks. Pre-war productivity at 10 m already integrates soil quality where it mattered for farming. |
| Spring 2025 greening ("greens after rain", notes_regrowth Q7c) | Not included | It comes before the October ceasefire, and notes_regrowth shows that greening tracks the absence of people (67.5% vs 46.7%). Including it would reward inaccessible land. The winter 2025-26 version is not on disk. Open question 3. |
| S2 BSI / NDBI change | Not included | Clearing an orchard raises BSI as much as rubble does. These indices do not separate the fastest class (cleared soil) from the slowest (rubble). That separation is Step 2's job. |
| Distance to the border / access line | Not a criterion | It describes policy, not land (notes_step3 problem 2). It is handled as a constraint and a reporting split. |
| Crop type (tree vs field) | Not a separate criterion | Cleared orchard land can go into annual crops in one season. The time cost of a destroyed orchard enters through vegetation remaining. Open question 4. |

## 4. Weights

Baseline: **condition 0.35, productivity 0.25, vegetation remaining 0.20, road 0.20.** Linear weighted sum of 0–1 criteria (weighted linear combination; Malczewski 2006 reviews it as the most common GIS-MCDA rule).

| Weight | What the literature supports | What is my judgment |
|---|---|---|
| condition 0.35 (largest) | FAO (1976) land evaluation rates land by its most limiting quality. Rubble and structures stop cultivation until cleared, whatever else is true (plan Step 2 class table). The dNBR study supports severe surface damage needing active remediation. In notes_regrowth, rising VV and BSI went with less vegetation return (signs stable in 5/5 folds). That outcome is vegetation, not farming, so it supports the direction only. | The value 0.35, i.e. "a bit more than any other", rather than a hard limiting-factor rule. Open question 1. |
| productivity 0.25 | It is one of the plan's named criteria. Land that produced well before the war returns more food per hectare once worked, and it carries the soil and water quality we cannot map. In notes_regrowth, higher pre-war mean NDVI went with more return (5/5 folds; same caveat). | The value. |
| veg_remaining 0.20 | Udovychenko & Petrovskyi (2025) on lighter damage recovering faster (weak). Yin et al. (2025) on the 5–7 years orchards need. | The value, and the choice of autumn 2025 as the state "now". |
| road 0.20 | The plan names road access. Nothing in the reference files quantifies its importance for rehabilitation in Gaza. | Value and anchors. Its effective influence is smaller than 0.20, because most blocks are within 200 m of a main road (median criterion 0.90). |

- **Not used:** random-forest importances (plan 9.5), and the 2014 or ceasefire-regrowth models (notes_step3, notes_regrowth: the outcome measured weeds or access, not farming).
- **Equal weights** are run as an alternative: Spearman 0.982, retention 0.875. The baseline weights matter less than the choice of criteria.

## 5. Sensitivity analysis

**Method.** Each weight was multiplied by 0.5 and by 1.5 in turn, and all weights renormalised to sum 1 (the others keep their ratios), which gives 8 settings. Each setting was compared with the baseline over the 19,195 ranked blocks on two measures:
- Spearman ρ of the block scores;
- the share of baseline top-decile **area** that stays in the top decile (top decile = top 10% of ranked area).

`robust_top_decile_count.tif` counts, per block, in how many of the 9 settings (baseline + 8) it is top decile, following Chen et al. (2010): map where the ranking changes, not only one stability number.

| Setting | Spearman | Top decile retained |
|---|---|---|
| condition × 0.5 / × 1.5 | 0.968 / 0.983 | 0.864 / 0.903 |
| productivity × 0.5 / × 1.5 | 0.968 / 0.981 | **0.772** / 0.849 |
| veg_remaining × 0.5 / × 1.5 | 0.983 / 0.990 | 0.826 / 0.831 |
| road × 0.5 / × 1.5 | 0.982 / 0.987 | 0.898 / 0.931 |
| *alternative:* equal weights | 0.982 | 0.875 |
| *alternative:* productivity = pre-war peak | 0.962 | 0.781 |
| *alternative:* add OSM water at 0.15 | **0.905** | **0.596** |
| *alternative:* exclude the whole OCHA 1 km band | – | 0.784 |

**Reading.**
- The overall order is very stable (ρ ≥ 0.97 for every weight change). The top-decile boundary is less stable: 7–23% of its area changes with a single ±50% change. The ranking is most sensitive to the productivity weight.
- Recommendations should be framed at two levels: the 661 ha in the top decile under all 9 settings, and the 1,199 ha baseline top decile as the wider pool.
- Adding the OSM water layer moves the ranking far more than any weight change: 40% of the top decile is replaced. That is the case against using a layer that measures mapping effort: it would not be a small correction.
- Excluding the whole 1 km band (instead of 300 m) replaces 22% of the top-decile area. The constraint choice matters about as much as the most sensitive weight.
- The sensitivity analysis covers the weights only. It does not test the criteria's measurement error (the proxy, OSM completeness), which is likely larger.

## 6. Access, and what the ranking does not see

- **Proxy recalibrated on the full footprint.** The per-governorate June 2026 accessible shares from `outputs/regrowth/access_calibration.csv` were reapplied to all footprint pixels, with distance to the land border computed locally: the Strip outline where it meets the OCHA perimeter band, i.e. the Israel fence plus the Egypt border, without the coast. By construction the shares beyond the line match: North Gaza 12.2%, Gaza 35.1%, Deir al-Balah 57.2%, Khan Younis 25.2%, Rafah 2.8%.
- **The resulting thresholds are 0.0–1.7 km further from the border than in notes_regrowth** (North Gaza 3.11 vs 3.14 km, Gaza 3.18 vs 2.75, Deir al-Balah 2.46 vs 2.01, Khan Younis 4.75 vs 3.03, Rafah 4.02 vs 3.91). **Checked 15 Nov (`17_access_check.py`): the thresholds here are the right ones.** The 7.7 km cap is not the cause (06's distances never exceed 6.1 km). For 591 of its 3,600 on-grid points, 304 of them in Khan Younis, script 06's `dist_perim` is the distance to the nearest edge of the Strip *including the coast* (it matches that distance to a median of 109 m), so coastal cropland such as al-Mawasi was treated as close to the border. Applying this script's land-border distance to 06's own points reproduces the thresholds here (Khan Younis 4.67 km against 4.75 km on all pixels). Either way the proxy is a share-matching device, not a mapped line.
- **Use.** The proxy is a reporting split only (`top_decile_ha.csv`). It is never a weight or an exclusion. Under it, 524 of the 1,199 top-decile ha would be workable today, 386 of them in Deir al-Balah. North Gaza's 281 top-decile ha are almost all beyond the current line (5 ha accessible), and Rafah's are entirely beyond it.
- **What the ranking cannot see.** Ordnance, soil contamination, tenure and owner presence, irrigation infrastructure (wells, pipes, power), and shelters on fields. notes_regrowth found 6.4% of accessible damaged cropland below bare-soil NDVI in summer 2026, consistent with tents. The Deir al-Balah land that ranks highest is also where very large numbers of displaced people sheltered. High vegetation remaining there means less clearing; it does not mean the field is free (*interpretation, unverified on imagery*).

## 7. Limitations

- **Access restrictions.** In June 2026, 65% of the land was access-restricted (OCHA) and 27% of cropland was accessible (FAO-UNOSAT, press). There is no GIS layer of the line. The ranking assumes the pre-war status quo of access. The current-access split uses the **unverified distance proxy** from notes_regrowth. It assumes the line runs parallel to the land border within each governorate, ignores salients and the Netzarim corridor, and gets the 2026 westward shift only as one Strip-wide scaling (Rafah fixed). Replace it with the FAO-UNOSAT accessibility polygons if they are released.
- **Unexploded ordnance.** No public spatial data. The UN factsheet (June 2026) says EO "can be found throughout Gaza" and its data "do not indicate the absence of contamination elsewhere". Every top-ranked block needs EO survey before work. This is not modelled and cannot be.
- **Soil contamination** (munitions residues, asbestos and other demolition debris, fuel, sewage from damaged networks): not observable from these sensors. Nothing here says a top-ranked block is safe to cultivate.
- **Condition proxy.** Two signals stand in for Step 2: S1 VV change, where rising backscatter as a rubble signal is documented for built-up areas only (references_methods J, flag 8), and distance to UNOSAT building points, whose class coding is inferred (data/README). Until the condition classifier exists, the condition criterion is the weakest-validated input with the largest weight.
- **Productivity.** NDVI is not yield. Greenhouses (NDVI near 0 under plastic) score low in mixed blocks. Rotating fields have flat harmonic curves, so their annual mean is lower than their real output.
- **Vegetation remaining.** Autumn only. It is uninformative where the pre-war autumn was bare (rainfed winter crops). Those pixels are left out of the block mean, and blocks with none take the median.
- **Roads.** OSM, Nov 2026 snapshot. It includes destroyed and military-built roads, and only 3 ways carry `damage=destroyed`. The Strip's road network is dense, so this criterion separates little.
- **No validation.** No outcome from the current war validates the ranking (notes_regrowth Q7). The plan's check (section 9.5: about 300 hand-labelled accessible damaged points, cultivated or not, from 2026 imagery) has not been done.
- **Weights are value judgments.** The sensitivity analysis shows how far the ranking depends on them. It does not make them right.

## 8. Open questions for the student

1. **Weighted sum or limiting factor?** FAO (1976) logic would cap a block's suitability at its worst quality, e.g. score = min(condition, weighted rest). The weighted sum lets high productivity compensate for debris. Clearance-first blocks are already split off, which partly does this. Decide which you want to defend.
2. **Is the 300 m hard constraint right?** The alternatives are 1 km (22% of the top decile changes) or the current proxy line. The plan says "assume access restored"; "restored to the pre-war 300 m regime" is my reading.
3. **Winter 2025–26 greening as a condition input** (notes_regrowth Q7c). It is not on disk. It would need an EE run, and it carries the access confound. My recommendation is to leave it out.
4. **Crop type.** Should a cleared orchard be scored as "replant orchard" (5–7 years) or "switch to annuals" (one season)? The score implicitly assumes the second. That is a choice for the rehabilitation strategy, not for remote sensing.
5. **Step 2 hand-off.** When the condition classifier exists, run `python -I 09_suitability.py --condition <raster>` (classes 0–3 on the shared grid, anything else = no data). Check whether clearance-first hectares and the top decile change much from this proxy run, and report it.
6. **Validation set** (plan 9.5): about 300 accessible damaged points labelled cultivated or not from 2026 imagery, stratified by score decile. Use it to test whether top-ranked blocks are the cultivated ones. Without it the ranking is unvalidated.
7. **Food capacity** (Step 5): top-decile ha × PCBS 2010/11 yields (references_found 8) gives an order of magnitude only. Use the 661 ha robust set as the low figure and 1,199 ha as the high figure.
8. **Ask FAO-UNOSAT for the accessibility polygons** (15 Oct 2025, 24 Jun 2026). They would replace the weakest layer in the access split.

## 9. The three assumptions, swapped for their alternatives (added 16 Nov 2026)

Script `21_assumption_alternatives.py`, outputs `outputs/suitability/assumption_alternatives.txt` and `.csv`. It re-scores the adopted `blocks_ranked.csv`; nothing in the adopted run is changed. This answers open questions 1, 2 and 4 of section 8 with numbers. The top decile is always the best 10% of whatever area is ranked in that scenario.

| Scenario | Ranked ha | Top decile ha | Baseline top decile kept | Robust core (404 ha) kept | Spearman | N. Gaza | Gaza | Deir al-Balah | Khan Younis | Rafah |
|---|---|---|---|---|---|---|---|---|---|---|
| Baseline: weighted sum, 300 m, annual crops | 8,374 | 837 | 100% | 404 | 1.00 | 218 | 201 | 289 | 111 | 20 |
| 1a Limiting factor: minimum of the four criteria | 8,374 | 837 | 44% | 263 | 0.54 | 54 | 116 | 485 | 165 | 17 |
| 1b Limiting factor: min(condition, weighted rest) | 8,374 | 837 | 71% | 380 | 0.83 | 157 | 163 | 394 | 110 | 13 |
| 2 Exclude the whole 1 km band | 6,011 | 601 | 72% | 350 | 1.00 | 88 | 140 | 266 | 90 | 17 |
| 3a Cleared-orchard blocks set aside for replanting | 5,876 | 587 | 52% | 231 | 1.00 | 96 | 104 | 231 | 128 | 28 |
| 3b Productivity credit cut by the lost-orchard share | 8,374 | 837 | 55% | 275 | 0.83 | 155 | 184 | 267 | 182 | 50 |
| All three (1b + 2 + 3a) | 3,912 | 391 | 35% | 198 | 0.85 | 6 | 27 | 246 | 100 | 11 |

- **Orchard proxy.** ESA WorldCover 2021 class 10 (tree cover), new raster `outputs/damage/rasters/worldcover_class.tif`: 5,192 ha of the 15,075 ha footprint. A "cleared-orchard" block is at least 50% tree cover in 2021 with under half its expected autumn vegetation left: 2,498 ha of ranked land (30%), and 402 ha of the baseline top decile (48%). *Unvalidated:* WorldCover trees are not all orchards, and vegetation remaining is autumn only.
- **The orchard assumption matters most.** Nearly half the baseline top decile is former orchard, ranked high because orchards were the most productive land. Scoring it as land to replant (five to seven years to bear) removes about half the top decile either way it is done.
- **The pure limiting factor (1a) is the largest single change**, but it mostly re-ranks on vegetation remaining, the lowest criterion almost everywhere (median 0.16), so it rewards land that is still green. The milder form (1b) keeps 71% and 380 ha of the robust core.
- **The 1 km band (2)** removes 2,363 ha from ranking and cuts North Gaza's top decile from 218 to 88 ha.
- **Deir al-Balah is first in every scenario** (231 to 485 ha) and holds 63% of the top decile when all three alternatives are applied. **North Gaza depends most on the assumptions:** 218 ha in the baseline, 6 ha with all three.
- **179 ha of the robust core is top decile under the baseline, all nine weight settings and every single alternative** (1a, 1b, 2, 3a, 3b): Deir al-Balah 132, Khan Younis 36, Gaza 5, Rafah 4, North Gaza 2. That is the strictest "start here" set.
- Decision (main session's default, student may overrule): the adopted ranking keeps the baseline assumptions; this table is reported as assumption sensitivity.
