# Step 2: land-condition classifier (`16_classify.py`, `outputs/classify/`)

13 Nov 2026. Rerun: `python -I 16_classify.py` (about 5 min with the CV cache, about 15 min without; delete `outputs/classify/cv_cache.json` to recompute CV). `python -I 16_classify.py check` runs the area-estimation self-check. After `python -I 09_suitability.py --condition outputs\classify\condition.tif`, run `python -I 16_classify.py compare`.

## Circularity caveat (read first)

Every label, for training and for testing, was assigned by Claude (an AI model) from image chips. The main evidence in those chips was the same Sentinel-2 autumn 2022 and 2025 composites the classifier uses as features (plus NDVI panels and a January 2025 Esri basemap). So:
- all accuracies below measure **agreement with model-assisted labels, not accuracy against ground truth**;
- they are partly circular and probably optimistic, most of all for the S2 features;
- the two test passes (A, B) come from the same model, so their 89% agreement is self-consistency, not independent verification.

The script picks up the student's labels (`label` in `area_sample.gpkg`) automatically on rerun and reports accuracy and area against them separately (`ref = student` rows). That subset has not been labelled yet.

## Design and choices

**Classes.** 0 intact cropland/orchard, 1 cleared/bare, 2 rubble/structures/earthworks, 3 greenhouse.

**Data.** Training: 800 candidates (`candidates_merged.csv`). `stratum` and `guess_class` are dropped on load and asserted absent from every feature list. Test: the 300-point simple random area sample (`area_merged.csv`).

**Leakage.** 6 candidates within 50 m of an area-sample point are dropped, leaving 794 for training (63 intact, 424 cleared, 273 rubble, 34 greenhouse). I used 50 m, not the README's 30 m flag, because the 5x5 neighbourhood features share pixels up to 40 m apart.

**Features** (all from the shared-grid rasters, so they can be mapped):
- `S2` (24): Oct-Nov 2025 B2, B3, B4, B8, B11, B12, NDVI, NDBI, BSI; their change from Oct-Nov 2022; 5x5 mean and SD of NDVI and BSI; Step 1 autumn-2025 index z and NDVI residual d.
- `S2+S1` (31): adds Sentinel-1 VV and VH 2025, dVV, dVH, VV-VH, and 5x5 mean and SD of VV.
  - No correction for the Sentinel-1A/1C VH offset. Training and mapping use the same composite, so a constant offset is absorbed by the tree thresholds.
- `emb` (128): AlphaEarth embeddings 2022 + 2025 at the point. `S2+S1+emb`: everything.
  - Embeddings exist only at the 1,100 points, not on the grid.
- UNOSAT building and greenhouse distances are not features. The rubble and greenhouse strata were drawn from them, and the map is meant to be image-based.

The script asserts that the features computed from the rasters equal the parquet values at all 800 candidates.

**Models.** Random forest (400 trees, sqrt features) and histogram gradient boosting (lr 0.05, 250 iterations, 15 leaves, L2 = 1). Both use their defaults, untuned: with about 800 noisy labels, tuning would mostly fit noise. Balanced class weights are multiplied into the sample weights.

**Label noise.** I compared three schemes:
- `equal`: every label has weight 1;
- `conf`: weight = confidence / 3;
- `drop1`: the 296 confidence-1 labels are removed.

All CV scores use only held-out points with confidence >= 2, because scoring on guesses would reward fitting the guesses.

**Validation.** 5-fold StratifiedGroupKFold on 1 km blocks. For the chosen configs I also ran random folds, 2 km blocks and two more fold seeds. Selection uses block CV only. The area sample is never used to choose anything. Its scores are listed for every config (`test_area_sample.csv`) for information only.

**Selection rule.** Model and noise scheme are chosen once, by mean block-CV macro-F1 over all mappable configs of both class schemes. The best feature set is then chosen per scheme. This keeps the 4- vs 3-class comparison down to greenhouse handling.
- Disclosure: my first rule picked the best single config per scheme. It chose GB for 3 classes (0.803) over RF (0.795). That gap is smaller than the fold-seed spread (about 0.02-0.07), and it confounded the 4-vs-3 comparison (RF vs GB). I changed the rule after I had seen the area-sample table, so the test is not perfectly blind to this one decision. Under the old rule the 3-class GB model scored consensus OA 0.816.

## Results

### 1. Block CV (macro-F1 on held-out confidence >= 2 points; full table `cv_results.csv`, plot `cv_comparison.png`)

| Features (best of model x noise) | 4-class | 3-class (0/1/2) |
|---|---|---|
| S2 | 0.637 | 0.762 |
| S2+S1 | 0.687 | 0.803 |
| emb | 0.790 | 0.845 |
| S2+S1+emb | 0.784 | 0.848 |

| Choice | Mean macro-F1 over mappable configs |
|---|---|
| RF / GB | **0.714** / 0.694 |
| conf / equal / drop1 | **0.714** / 0.700 / 0.698 |

- **Chosen: random forest, S2+S1, confidence weights, for both schemes.** Block-CV macro-F1 / OA (clean points): 4-class 0.687 / 0.793; 3-class 0.795 / 0.821.
- **Sentinel-1 helps:** macro-F1 rises in 10 of the 12 model x noise x class-scheme combinations, by +0.02 to +0.06 (4-class GB is mixed: -0.01 to +0.02), and VV/VH features rank 5th to 7th in RF importance. This is the first evidence in the project that radar adds information on farmland. It is still agreement with S2-based labels, so it is not a check of "rubble raises backscatter".
- **Embeddings help more:** +0.10 (4-class) and +0.04 (3-class) over S2+S1 in CV.
  - Most of the 4-class gain is greenhouse F1 (0.75 with embeddings vs 0.40 without).
  - On the area sample the 3-class gain is +1.5 to +3.5 OA points (e.g. RF emb conf 0.876 vs 0.861 on consensus).
  - The map does not use them: they exist only at the points, and a 128-band wall-to-wall download was not cheap enough for this step. This is a finding and an option, not a dead end (see limitations).
- **Label noise:** confidence weights beat dropping the guesses (4-class mean 0.714 vs 0.674; 3-class tie at 0.80). Dropping 37% of labels costs more than their noise, which matches Pelletier et al. (2017): RF tolerates moderate label noise.
- **Block size and leakage:** for the chosen 3-class model, random-fold F1 is 0.793, against 0.783 (2 km blocks) and 0.787-0.795 (1 km blocks, three seeds). For 4 classes, random folds score below block folds (0.622 vs 0.620-0.687). Spatial leakage is not detectable at this sample density: candidates are at least 30 m apart and spread over 15,000 ha. The fold-seed spread (up to 0.07 for 4 classes, from the 34 greenhouses) is the bigger uncertainty. CV differences under about 0.03 are noise.

### 2. Greenhouses: 4-class vs 3-class + FAO greenhouse points

Diagnostic on the candidates (`greenhouse_rule.csv`), comparing FAO points against Claude's class-3 labels:
- Candidates within 15 m of an FAO **destroyed** point (status 1): only 5 of 86 are labelled 3; the rest are 35 cleared, 42 rubble, 4 intact.
- Candidates within 15 m of a non-destroyed point (status 2, 3 or 6): 25 of 49 are labelled 3.
- Rule "any status within 15 m": precision 0.22, recall 0.88. Rule "status 2/3/6 within 15 m": precision 0.51, recall 0.74.

Design: the 3-class model is trained on 0/1/2 (the label-3 points are removed). Footprint pixels within 15 m of a non-destroyed FAO greenhouse point (4,294 of 8,872 points, Dec 2024) become class 3. Destroyed greenhouse sites are left to the model, so they come out cleared or rubble. That matches the labelling guide ("frames gone: class 1, former greenhouse").

| Area sample, RF S2+S1 conf | 4-class | 3-class + FAO |
|---|---|---|
| OA consensus (n = 267) | 0.850 | **0.861** |
| kappa consensus | 0.727 | **0.746** |
| OA resolved / A / B (n = 300) | 0.827 / 0.813 / 0.807 | **0.843 / 0.830 / 0.810** |
| Greenhouse map area | 77 ha | 33 ha |
| Greenhouse at the 2 reference points | both missed | both missed |

**Recommendation: the 3-class model + FAO greenhouses** (`condition.tif`).
- It is slightly better on every test reference, though within sampling error (SE about 2 points).
- Its class 3 comes from an independent, dated source with a stated status, instead of 34 training labels that four labelling agents applied inconsistently (22-54% "3" for the same "former greenhouse" situation).
- The 4-class model's greenhouse class was wrong at both of its area-sample predictions, and its CV greenhouse F1 is 0.40.
- Neither model's greenhouse accuracy can be estimated: the area sample has 2 greenhouse points, and both models miss both. Greenhouse hectares are therefore not quotable.

### 3. Test on the area sample (recommended model; `confusion_3c_*.csv`, `confusion_area_sample.png`)

Consensus points (A = B, n = 267). Rows = reference, columns = map:

| | intact | cleared | rubble | greenhouse |
|---|---|---|---|---|
| intact | 13 | 2 | 0 | 0 |
| cleared/bare | 2 | 135 | 11 | 1 |
| rubble/structures | 4 | 15 | 82 | 0 |
| greenhouse | 1 | 0 | 1 | 0 |

- **OA: 0.861 on consensus points, 0.830 against A alone, 0.810 against B alone, 0.843 against resolved labels.**
- Per-class F1 (consensus): intact 0.74, cleared 0.90, rubble 0.84, greenhouse 0.
- As in the labeller disagreements, the main confusion is cleared vs rubble (26 of 37 errors).
- Consensus points are not a probability sample: they drop the 33 hardest points, so 0.861 is an upper figure. A, B and resolved use all 300 random points. Because the sample is simple random, those sample accuracies are design-unbiased for the footprint (as agreement with Claude's labels).

### 4. Error-adjusted area (Olofsson et al. 2014; `area_estimates.csv`, `area_estimates.png`)

**Method.** The sample is simple random, so map classes act as post-strata. The estimator is p̂_k = Σ_i W_i n_ik / n_i, and its variance is the stratified formula. The reference is the **resolved** label: consensus, otherwise the more confident pass (ties go to A). I did not use consensus-only points here, because dropping the 11% disagreements would break the probability sample. A and B alone serve as sensitivity checks. The script asserts the arithmetic on a hand-worked 2-class example and on a perfect map.

**Footprint (15,075 ha), recommended map:**

| Class | Map ha | Adjusted ha | 95% CI (±) | User's acc | Producer's acc | Adjusted with A / B |
|---|---|---|---|---|---|---|
| intact | 1,282 | **971** | 299 | 0.64 | 0.85 | 1,024 / 915 |
| cleared/bare | 8,086 | **8,100** | 573 | 0.88 | 0.88 | 7,752 / 8,224 |
| rubble/structures | 5,674 | **5,901** | 586 | 0.84 | 0.81 | 6,196 / 5,832 |
| greenhouse | 33 | 104 | 145 | (n too small: 2 reference points, 1 mapped) | | |

Area-weighted OA 0.84 (resolved). The map overstates intact land: about 1,280 ha mapped vs 970 ± 300 ha estimated. The reference pass changes cleared and rubble by up to ±350 ha, which is within the CIs.

**Per governorate** (n = 50-77 per governorate):
- Cleared and rubble estimates are usable. Examples, adjusted ha ± 95% CI:
  - North Gaza: cleared 2,118 ± 273, rubble 910 ± 273
  - Gaza: cleared 1,855 ± 373, rubble 1,268 ± 381
  - Deir al-Balah: cleared 726 ± 202, rubble 1,286 ± 238
  - Khan Younis: cleared 2,078 ± 434, rubble 1,841 ± 251
  - Rafah: cleared 1,267 ± 104, rubble 666 ± 92
- **n is too small for intact anywhere except Deir al-Balah** (13 reference points: 496 ± 174 ha). It is also too small for greenhouse in every governorate. Rows with fewer than 5 reference or map sample points are flagged `n too small` in the CSV. Do not quote those numbers.

### 5. Wall-to-wall map

- `condition.tif`: uint8, classes 0-3, 255 outside the footprint, on the shared grid. It is a copy of `condition_3c.tif`; the 4-class version is `condition_4c.tif`.
- `condition_maxprob.tif`: maximum class probability × 100 (uint8, 255 = nodata). Mean 71% over the footprint. For FAO-greenhouse pixels it holds the model's 0/1/2 probability, not a greenhouse confidence.
- Map areas: intact 1,282 ha, cleared 8,086 ha, rubble 5,674 ha, greenhouse 33 ha (`condition_map.png`).

### 6. Effect on the Step 4 ranking (`outputs/classify/suitability_change.txt`)

`09_suitability.py` has no output option. The interim results were therefore copied to `outputs/suitability_proxy/` first (66 files). Then `09_suitability.py --condition outputs\classify\condition.tif` was run, which rewrote `outputs/suitability/`.

| | Proxy | Classifier |
|---|---|---|
| "Clearance first" (blocks with majority class 2) | 717 ha | **4,383 ha** |
| Greenhouse stratum | 41 ha | 0 ha (class 3 is never the block majority) |
| Ranked area | 11,999 ha | 8,374 ha |
| Top decile | 1,199 ha | 837 ha |

- Top-decile overlap: **647 ha (54% of the proxy top decile)**.
- Spearman of the score on blocks ranked in both: **0.84**. Spearman of the condition criterion alone: 0.45.
- Top decile by governorate (proxy → classifier): North Gaza 281 → 218, Gaza 219 → 201, Deir al-Balah 526 → 289, Khan Younis 141 → 111, Rafah 32 → 20.

The classifier sees far more rubble/structures than the building-point proxy did, so it moves about 3,700 ha out of the ranking into "clearance first". The ranking order inside the remaining land changes moderately.

## Limitations

1. **Circular, model-assisted labels** (see top). No ground truth, and the student subset is still pending.
2. **Greenhouses cannot be validated:** 2 test points. FAO points are from Dec 2024, and the 15 m radius and status filter are calibrated against Claude's candidate labels.
3. **Embeddings are not in the map.** They give +0.04 macro-F1 for 3 classes in CV and +1.5-3.5 OA points on the test. A wall-to-wall map would need a 64-128-band Earth Engine download on the grid. The tiled 400 x 400 pattern in `07_features.py` would do it, at roughly 2 x 99 tiles. Worth it only if the student-label check confirms the gain.
4. **Cleared vs rubble is the main error** (also the main disagreement between labellers). The cost-sensitive weighting in the plan (rubble-as-cleared costs more) is not applied. Olofsson adjustment corrects the areas but not the per-pixel map.
5. Hyperparameters are not tuned. CV estimates vary by up to 0.07 between fold seeds, so small differences between configs are noise.
6. **Intact is over-mapped** (user's accuracy 0.64), mostly at the expense of rubble. Per-governorate intact areas are not estimable.
7. The no-war fallow vs cleared distinction is not made: both are class 1, as in the labelling guide.

## Suggested paragraph for the write-up

> We classified the 15,075 ha FAO-UNOSAT cropland footprint into intact, cleared/bare, rubble/structures and greenhouse with a random forest. Inputs were autumn 2025 Sentinel-2 bands and indices, their change since autumn 2022, 5x5 neighbourhood statistics, our Step 1 damage index and Sentinel-1 backscatter. The model was trained on 794 points, with label confidence used as sample weights. Greenhouses were taken from non-destroyed FAO-UNOSAT greenhouse points rather than learned, because the training labels for damaged greenhouses were inconsistent. In 1 km spatial block cross-validation, Sentinel-1 added 3-5 points of macro-F1 and AlphaEarth embeddings a further 4 points. Embeddings were not used in the map because they were available only at the sample points. On an independent simple random sample of 300 points, the map agreed with the reference labels at 81-86% (κ = 0.66-0.75), depending on which labelling pass is used. Error-adjusted areas (Olofsson et al. 2014) were 8,100 ± 570 ha cleared or bare, 5,900 ± 590 ha rubble or structures and 970 ± 300 ha intact; greenhouse area could not be estimated. Both training and reference labels were assigned by an AI model (Claude) from the same Sentinel-2 imagery, so these figures measure agreement with model-assisted interpretation, not accuracy against field data. [Add the student-label comparison here when available.]

## Update, 16 Nov 2026: student labels and the pre-war spring test

**Student labels.** The student labelled 100 area-sample points (A0001-A0100) in QGIS without seeing Claude's labels: 6 intact, 60 cleared/bare, 34 rubble/structures, 0 greenhouse (Claude pass A on the same points: 6 / 51 / 43). Files: `outputs/labels/claude/agreement.txt`, `student_vs_claude.csv`.

| Comparison | n | Agreement | Kappa |
|---|---|---|---|
| Map vs Claude consensus | 267 | 86.1% | 0.75 |
| Claude pass A vs pass B | 300 | 89.0% | 0.80 |
| Map vs student | 100 | 69.0% (± 9) | 0.43 |
| Claude pass A / B vs student | 100 | 68.0% / 70.0% | 0.41 / 0.44 |

- 28 of the 32 student-vs-pass-A disagreements are class 1 vs 2; in 19 the student said 1 and Claude said 2. Where the two Claude passes agree (87 points) the student agrees on 73.6%, so the gap is systematic, not label noise. More Claude passes with voting would not close it.
- Olofsson areas with the student's labels as reference: cleared/bare 8,978 ± 1,237 ha, rubble/structures 5,099 ± 1,268, intact 999 ± 712. They overlap the Claude-reference estimates (8,100 ± 573, 5,901 ± 586, 971 ± 299) and put about 800 ha less in rubble/structures.
- Class definition, clarified with the student: class 0 means vegetated in autumn 2025. Bare but undamaged plots (often sharp-edged rectangles) are class 1 with the note "fallow"; the student noted 5 of 60 class-1 points that way. Footprint pixels with autumn NDVI >= 0.35 (368 ha) are 95-97% mapped intact; the uncertain zone is NDVI 0.15-0.35 (5,050 ha).

**Pre-war spring features: tested, not adopted.** At the student's request a Mar-May 2023 Sentinel-2 composite (`outputs/features/s2_spring23.tif`) was added as three features (spring NDVI, spring BSI, autumn-2025 NDVI minus spring NDVI; feature set `S2+S1+spr` in `16_classify.py`).

| | Autumn-only (adopted) | With spring 2023 |
|---|---|---|
| Block-CV macro-F1, 3-class RF, conf weights | 0.795 | 0.806 |
| Map vs Claude consensus (267) | 86.1% | 86.5% |
| Map vs student (100) | 69 / 100 | 69 / 100 |
| Student 1 mapped as 2 (rubble over-call) | 16 | 16 |
| Mapped ha intact / bare / rubble | 1,282 / 8,086 / 5,674 | 1,253 / 8,136 / 5,654 |

- 5 of 300 sample points change class between the two maps, none of them among the student's 100. The three spring features rank last-but-few in importance (0.016-0.019 each, against 0.10 for the top feature).
- Decision rule set by the student: adopt the spring map only if it agrees better with the student's labels. It does not, so the autumn-only map stays. `S2+S1+spr` remains in `FSETS` (its CV and test rows are in `cv_results.csv` and `test_area_sample.csv`) but is not in `MAPPABLE`. After the rerun `condition.tif` is byte-identical to the pre-test map.
- The spring variant is kept in `outputs/classify_spring/` and `outputs/suitability_spring/`. Comparison script: `20_spring_compare.py` (output `outputs/classify/spring_vs_autumn.txt`).
- Reading: the CV gain (+0.011) is inside the fold-seed spread (about 0.03). What limits the map is the 10 m pixel and where labellers draw the bare-soil / rubble line, not the season of the imagery.
