# Step 3, exploratory: a small recovery model for the 2014 patches

Written 13 Nov 2026 from `13_recovery_2014_model.py`. All numbers come from `outputs/recovery/model/` (`results.txt`, `km.csv`, `cox.csv`, `cv.csv`, `km_curves.png`, `patches_outcome.csv`) unless marked *interpretation*. **This analysis is exploratory. It does not feed the Step 4 ranking.** The main Step 3 results are still the two descriptive analyses in `notes_step3.md` and `notes_regrowth.md`.

## Verdict

1. **Conflict loss in 2014 lasted longer than placebo-year loss. That part is a real signal.** By the second Sep–Nov season, 14.6% of the 2014 patches (21/144) were back to expected NDVI. The placebo patches flagged by the same rule reached 25.5% (2019, 12/47) and 30.6% (2020, 26/85). Pooled Cox model over the first 2 seasons: conflict HR 0.45 (95% CI 0.27–0.77). Adjusted for the four predictors: 0.34 (0.19–0.62).
2. **The model cannot predict which 2014 patches recovered. Its skill is indistinguishable from noise.** Recovered-by-2-seasons logistic, 1 km spatial block CV: out-of-fold AUC 0.42 (block-bootstrap 95% CI 0.31–0.55). Brier skill against the no-predictor baseline is −0.06, so it does worse than predicting the base rate. Leave-one-governorate-out gives AUC 0.46 (0.34–0.60). The Cox out-of-fold C-index over the full 8 seasons is 0.60 (no interval computed).
3. **The one factor with a consistent direction, pre-damage greenness, behaves the same in the placebo years.** Higher pre-damage Sep–Nov NDVI goes with slower return: HR 0.59 per +0.1 NDVI (0.34–1.02) in 2014, and 0.52 (0.34–0.81) in the placebo patches. So it describes how NDVI loss on orchard and irrigated land behaves in general. It is not a conflict-recovery factor. The same placebo pipeline also gets *more* CV skill than 2014 (AUC 0.63, 0.53–0.73).

So the "what predicts recovery" model is noise. The only defensible model-based statements are the conflict-vs-placebo persistence difference in (1) and a descriptive direction for pre-damage greenness that is not specific to conflict.

## Design and judgment calls

**Units.** Connected Sep–Nov flag patches (8-connected, at least 5 px), made with the same rule and code as `04_recovery_feasibility.py` (imported, not copied): 144 patches / 2,551 px in 2014, 47 / 443 in 2019 and 85 / 896 in 2020. The counts match `units.csv`.

**UNOSAT extension: used to split the patches, not to add units.** The 5,593 damaged-agriculture polygons have a median size of 0.028 ha, and only 6.8% of pixels touching them show a 30 m NDVI drop (`notes_step3.md`). An unflagged UNOSAT polygon has no measured loss, so it has no recovery time; adding those polygons would add units that were "recovered" before follow-up began. I used UNOSAT overlap (at least 10% of the patch's pixels inside the 15 m-buffered polygons) as a higher-confidence subgroup instead. 104 of 144 conflict patches touch UNOSAT, against 14/47 and 21/85 placebo patches, which supports the 2014 detection again. Recovery does not differ by UNOSAT overlap: logrank p = 0.51, univariate HR 1.42 (0.75–2.69). Confirmed-damage patches recover the same way as the rest.

**Outcome.** For each later year, the patch-mean same-season (Sep–Nov) anomaly `da` uses the *same* pre-damage climatology and strip-wide shift as the detection step. A patch is recovered in the first year with `da ≥ −0.05` (the Step 3 spec), and the event time is that year. Patches that never reach it are right-censored at their last observed season. Follow-up runs to Sep–Nov 2022 for every case, since Sep–Nov 2023 is contaminated by the war: 8 seasons for 2014, 3 for the 2019 placebo, 2 for the 2020 placebo. Comparing the same season avoids phenology artefacts, at the cost of annual resolution and heavily tied event times (Efron ties in Cox). Conflict-vs-placebo comparisons use a **common 2-season horizon**, so differing follow-up cannot drive them. Sensitivity rule `z ≥ −1`, recovered by 2 seasons: 21.5% (2014), 25.5% (2019), 34.1% (2020). Same ordering, smaller gap.

**Predictors (pre-specified, 4, all available for 2025 land).** Pre-damage Sep–Nov NDVI (mean of the reference-year medians; this also stands in for tree/irrigated vs seasonal land), damage depth (−da in the damage window), log2 patch size, and distance to the land border. Effects are in fixed units (per 0.1 NDVI, per doubling, per km), so HRs compare directly between 2014 and the placebos. With 21 events at 2 seasons and 74 over 8, four predictors is already at the limit.
- *Left out:* governorate as a covariate (5 levels, 2014 counts 7–62 patches each). It is used for leave-one-governorate-out CV only. Water: the 139 OSM features are undated and mostly drinking-water points. Crater density: there is no comparable 2025 layer.
- *Univariate only:* distance to primary or secondary roads, from the 2026 OSM snapshot (that network predates 2014). HR 1.10 (0.91–1.32), nothing.

**Validation.** `GroupKFold(5)` over 1 km blocks (73 blocks; median 1 patch per block). Training patches within 300 m of any test patch are dropped. Leave-one-governorate-out is reported too. The no-predictor baseline is the training-fold prevalence (AUC 0.5 by construction). AUC intervals come from a block bootstrap of the out-of-fold predictions (2,000 resamples). Cox CIs use cluster-robust (sandwich) standard errors clustered on the 1 km block.

**Placebo test.** The identical pipeline (units, outcome, predictors, Cox, CV) runs on the 2019 and 2020 placebo patches.

## Results

**Share of patches not yet back to expected NDVI (Kaplan–Meier, `km.csv`)**

| Seasons after damage | 2014 (n=144) | Placebo 2019 (n=47) | Placebo 2020 (n=85) |
|---|---|---|---|
| 1 | 0.94 (0.89–0.97) | 0.94 (0.82–0.98) | 0.75 (0.65–0.83) |
| 2 | 0.85 (0.79–0.90) | 0.75 (0.59–0.85) | 0.69 (0.58–0.78) |
| 3 | 0.77 (0.69–0.83) | 0.70 (0.55–0.81) | – |
| 5 | 0.63 (0.54–0.70) | – | – |
| 8 | 0.49 (0.40–0.57) | – | – |

Logrank across the three cases: p = 0.014. Within 2014, by distance band, p = 0.0025. That p-value comes almost entirely from the >3 km band: 10 patches with 0 recoveries. 130 of 144 patches lie at 0.5–3 km, so distance has almost no spread to work with, and the Cox HR for distance is 0.84 per km (0.60–1.16).

**Cox hazard ratios** (HR > 1 means faster return to expected NDVI; `cox.csv`)

| Predictor | 2014, 8 seasons (74 events) | 2014, 2 seasons (21) | Placebo, 2 seasons (38) |
|---|---|---|---|
| Pre-damage NDVI, per +0.1 | 0.59 (0.34–1.02) | 0.69 (0.24–2.02) | 0.52 (0.34–0.81) |
| Depth, per 0.1 deeper | 0.92 (0.39–2.15) | 0.60 (0.11–3.44) | 1.33 (0.62–2.87) |
| Patch size, per doubling | 0.91 (0.75–1.12) | 0.92 (0.62–1.36) | 1.02 (0.69–1.50) |
| Distance to border, per km | 0.84 (0.60–1.16) | 1.01 (0.62–1.63) | 0.77 (0.56–1.05) |

Pooled 2-season model: conflict HR 0.45 (0.27–0.77) unadjusted, 0.34 (0.19–0.62) adjusted.

**Out-of-fold skill** (`cv.csv`; logistic model for recovered-by-2-seasons; Cox C-index over full follow-up)

| Set, CV, predictors | AUC (95% CI) | Brier skill vs baseline | Cox C |
|---|---|---|---|
| 2014, block-5, all 4 | 0.42 (0.31–0.55) | −0.058 | 0.60 |
| 2014, by governorate, all 4 | 0.46 (0.34–0.60) | −0.021 | 0.59 |
| 2014, block-5, depth only | 0.51 (0.40–0.64) | −0.001 | 0.58 |
| 2014, block-5, pre-NDVI only | 0.57 (0.45–0.69) | +0.007 | 0.64 |
| Placebo, block-5, all 4 | 0.63 (0.53–0.73) | +0.037 | 0.60 |
| Placebo, block-5, depth only | 0.50 (0.38–0.61) | +0.006 | 0.55 |

## Interpretation

- **Measures recovery or noise?** For the *outcome*, the placebo test separates the two. Conflict patches return more slowly than ordinary-year patches, including after adjusting for pre-damage greenness and depth, so this is not just regression to the mean on a deeper initial drop. For the *predictors*, the placebo test fails. Whatever the predictors pick up (mainly pre-damage greenness) is just as strong in non-conflict years. The pipeline measures "how NDVI loss on green Sep–Nov land behaves", not "what helps land recover from conflict damage".
- **Regression to the mean is smaller than expected.** About 70% of placebo patches are still low after 2 seasons. So most placebo flags are lasting land-use changes (for example orchard clearing), not one-season noise. This fits the `notes_step3.md` finding that noise-level 2021 flags follow a persistent curve. Depth has no effect in either set (HRs straddle 1), which is also what you would expect if regression to the mean were not driving anything.
- **Pre-damage greenness** (*interpretation*): high Sep–Nov NDVI marks orchards and irrigated plots. When they lose greenness, the land is either replanted with slow-growing trees or switched to an annual crop that does not match the old Sep–Nov level. Either way, `da` stays low for years. The same mechanism works in placebo years, so it is not a lesson about conflict. It is also partly built into the definition: the higher the reference, the more ground has to be made up.
- **Timescale:** about half of the 2014 patches had not returned to expected Sep–Nov NDVI after 8 seasons (2022). The per-patch figure, 37.5% recovered by 5 seasons, agrees with the pixel-level 35% "near normal" in Jul 2018 in `notes_step3.md`.

## Limitations

- **Small n, few events.** 144 patches, 21 recoveries at 2 seasons, 74 over 8. The CIs on every predictor HR except placebo pre-NDVI span 1. Four predictors at about 5 events per predictor (2 seasons) breaks the usual 10 events-per-variable rule; the 2-season Cox fits are fragile.
- **One small conflict of a very different kind.** 2014 means 315 ha of mostly orchard and irrigated land 0.5–3 km from the border, disrupted for months. In 2023–25, more than 85% of about 15,000 ha was damaged over more than two years, with soil disturbance, ordnance and long-term access closure. Nothing here can be transferred to 2025, and no probability or ranking should be computed for 2025 pixels.
- **Landsat 30 m.** It sees field-scale loss of green cover only, so crater-scale damage (most UNOSAT polygons) and damage to bare or greenhouse land are invisible. Median patch size is 8 px (0.7 ha), so patch means average few pixels.
- **NDVI return is not farming.** Weeds, a crop switch, or a different land use can all bring NDVI back (`notes_regrowth.md`). "Recovered" means "Sep–Nov NDVI back within 0.05 of the 2010–13 mean", nothing more.
- **Selection by the mask.** The cropland mask is WorldCover **2021**, so 2014 patches converted to built-up land by 2021 are left out (`notes_step3.md`, problem 1). The non-recovery share is therefore probably understated, and the "converted" outcome is not analysed.
- **Unequal reference periods.** The 2014 reference is 2010–13 with Landsat 7 adjusted to L8 (RMSE 0.03), and over 8 seasons it ages. Any slow land-use drift then counts as non-recovery. The placebo references are recent L8-only years. Part of the conflict-vs-placebo gap could come from this asymmetry (*unverified*). The 2-season horizon limits the ageing but not the sensor difference.
- **Placebo years are not clean.** There were short escalations in 2019, and the 2020 placebo has only 2 follow-up seasons.
- **Access confounding.** Distance to border stands in for access policy as much as for land. With 130/144 patches in one band, the data cannot separate the two.
- **Annual time resolution, discrete ties, and a strip-wide shift** taken from the full-strip median each year.

## Decision for the write-up

Report this as a short exploratory subsection after the descriptive 2014 results: the KM figure (`km_curves.png`), the conflict-vs-placebo HR, and the CV table with the placebo row. Say plainly: *2014 conflict loss persisted longer than ordinary-year loss (a real signal), but no available predictor forecasts which patches recover (spatial CV AUC 0.42, below the no-predictor baseline). The one stable association, slower return on greener pre-damage land, appears equally in non-conflict years.* Nothing from it goes into Step 4 weights or factor signs.

## What is unverified or not run

- No CI for the out-of-fold Cox C-index. No permutation test of the CV AUC; the block-bootstrap AUC interval already includes 0.5.
- The sensor and reference-age asymmetry between 2014 and the placebos was not tested, for example by re-running 2014 with an L8-only or a shorter reference.
- The UNOSAT overlap uses the same 15 m-buffered, 5 m-simplified dissolve as `04` (approximate).
- Patch polygons come from EE `reduceToVectors` (8-connected) on the same grid; the patch count matches `units.csv` exactly (144 / 47 / 85).
- Importing `04_recovery_feasibility.py` re-runs its `calibrate()`, which rewrites `outputs/recovery/l7_l8_calibration.csv`. I checked that the rewritten file is byte-identical (seeded sample).
- Installing `lifelines` into the `gaza` env downgraded pandas from 3.1.0 to 2.3.3 (`pip check` clean). The other scripts were not re-run under the new pandas.
