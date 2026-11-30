# Step 1 notes: harmonic NDVI baseline and post-war departure index

Script: `03_damage_baseline.py`. Outputs: `outputs/damage/`. Run date 12 Nov 2026.

## What was run

- Sentinel-2 L2A (`COPERNICUS/S2_SR_HARMONIZED`) over the GAUL Gaza boundary, masked with Cloud Score+ `cs_cdf >= 0.6`, NDVI from B8/B4. Images are **mosaicked per acquisition date**. Gaza falls across two tiles (36RXV, 36SXA), so without the mosaic one overpass would count twice and add duplicate, perfectly correlated residuals.
- Model per pixel, ordinary least squares (`ee.Reducer.linearRegression(numX, 1)`). The output was checked against the reducer itself: band `coefficients` is a numX x 1 array and band `residuals` is the RMS of residuals. Features: `[1, t, cos 2πt, sin 2πt, cos 4πt, sin 4πt]`, with t in years since 2017-01-01. Fit window 2017-01-01 to 2023-09-30.
- Two parallel computations:
  1. **Sample (numpy).** NDVI time series pulled at 3,000 random cropland pixels, 600 other Gaza land pixels and 500 control pixels. All model variants, the holdout and the threshold were done here with `np.linalg.lstsq`.
  2. **Full resolution (Earth Engine).** 10 m, the whole Strip, the chosen variant only: the area table.
- **Self-check passed.** Earth Engine coefficients match numpy least squares on the same pixel series to 6.8e-10. The sample estimate of the damaged share (spring 2024: 36.6%) also agrees with the full-resolution figure (35.0%).

## Data coverage (measured)

- 650 distinct acquisition dates, Jan 2017 to Nov 2025. Per year: 2017 54, 2018 71, 2019 72, 2020 74, 2021 73, 2022 71, 2023 72, 2024 71, 2025 92 (Sentinel-2C added).
- Clear observations per cropland pixel per year (median): 2017 **47**, 2018 55, 2019 57, 2020 58, 2021 56, 2022 57, 2023 59, 2024 60, 2025 76. **2017 is not sparse over Gaza.** Each pixel's fit has 365 to 389 clear observations (10th to 90th percentile).
- Clear observations per post-war window (median per pixel): spring 2024 16, autumn 2024 10, spring 2025 20, autumn 2025 14. No cropland pixel had fewer than `MIN_OBS = 3`.

## Decisions and reasons

### 1. Cropland mask: WorldCover v200 classes 40 + 10 (`cropland_mask()`, one swappable function)
- Areas inside the GAUL boundary: class 40 (cropland) is 9,211 ha and class 10 (tree cover) is 7,335 ha. Class 40 alone would cover only about 60% of FAO's 15,053 ha and would leave out the olive and citrus orchards. Together they total 16,537 ha, close to FAO's 15,053 ha.
- Cost: class 10 probably also contains some non-farm trees, such as parks and street trees (not quantified). Most greenhouses are **not** in either class: their bright plastic is usually mapped as built-up or bare. Replace the mask with the Yin / FAO–UNOSAT baseline when another agent finishes downloading it.

### 2. Is one stationary harmonic the right baseline? Partly, and the failures are predictable
The fitted pixels are in `sample_pixel_fits.png`, and their coordinates and scores are in `sample_pixels.csv`.
- **Single-crop fields and evergreen orchards fit well.** Field crop A and orchard B track the curve year after year, and orchard B's clearing in mid-2024 gives an index of −9.
- **Rotating fields fit badly** (pid 855). Summer crops in some years, winter crops in others and fallow in between: the harmonic averages them into a flat curve with a large residual spread. Such pixels cannot cross the threshold unless the loss is very large. Measured: to cross the threshold in spring, 29% of cropland pixels need a mean NDVI shortfall of more than 0.15. The median required shortfall is 0.11 in spring and 0.09 in autumn. **This makes the index conservative for field crops:** class 40 is flagged about half as often as class 10 (see results).
- **Greenhouses come out inverted** (pid 1224, confirmed on a 10 m RGB chip as a white block inside fields). NDVI was about 0 under plastic from late 2021, then rose to 0.15–0.5 after the war as soil and weeds were exposed, giving an index of +0.9 to +1.9. **An NDVI-departure index cannot measure greenhouse loss.** Greenhouses need a separate method, such as Yin's maps or a brightness/plastic index. The second greenhouse-like pixel (pid 1318) is ambiguous at 10 m and labelled unconfirmed.
- I kept the stationary harmonic, because it is the CS 371 model and works where it can work. The limits above are stated rather than patched. A per-year model, such as CCDC-style breaks, would handle rotation better but leaves plain linear regression.

### 3. Trend term b1: estimated, but **not extrapolated** ("clamped"), a departure from the plan
- Three versions were tested on the holdout (fit 2017–2021, predict Jan 2022 – Sep 2023, cropland sample):

| trend | median RMSE | median bias | bias 5–95% | pixels with abs(bias) > 0.1 |
|---|---|---|---|---|
| none | 0.113 | +0.026 | −0.073 … +0.134 | 13.7% |
| extrapolated (plan) | 0.108 | +0.007 | −0.111 … +0.110 | 12.6% |
| **clamped** | **0.105** | +0.014 | **−0.089 … +0.099** | **8.7%** |

- Without the trend, the baseline sits too low: NDVI was rising slightly before the war, so the model under-detects. Extrapolating the trend removes the median bias but widens both tails, because per-pixel slopes projected forward by 1–2 years create or hide departures. "Clamped" keeps `t` as a regression feature but caps it at the fit end when predicting (`design()` / `add_x()`), so the trend sets the end-of-period level and is not projected forward. It does best on every measure. The fitted coefficients are unchanged, so the CS 371 regression stays the same; only the prediction rule changes.
- Effect on the headline numbers (sample, damaged share): changing the trend version moves them by at most about 5 points (`variants_summary.csv`).

### 4. Residual spread: robust, same-season (`SD_METHOD = "season_iqr"`)
- **Residuals are heavy-tailed.** Median ordinary SD / robust spread (IQR/1.349) = 1.25. The ordinary SD is inflated by leftover cloud and haze outliers, so it shrinks the index by a pixel-dependent amount.
- **Residuals are heteroscedastic by season.** For class 40, the median robust spread is 0.103 in spring and 0.063 in autumn. Across all cropland, 40% of pixels have a spring/autumn spread ratio above 1.5 or below 0.67. Dividing a spring window by an all-year spread overstates spring departures, and dividing an autumn window by it understates autumn departures.
- Evidence from the control area (clamped trend): with an all-year robust spread, 9–10% of control pixels were flagged in the pre-war spring holdout seasons. With the same-season spread the figure is 4–5%, and the share of control pixels flagged in spring 2024 falls from 46% to 17%.

### 5. What the index is, and how to describe it
- `index = mean(observed − expected over the window's clear observations) / pre-war same-season robust spread`.
- It is **not a test statistic.** It does not scale with √n, the number of clear observations varies (10–20 per window), and residuals within a window are autocorrelated. Call it a **standardised departure index**: "the window's mean NDVI was X pre-war spreads below the seasonal expectation". The threshold is set from the empirical no-war distribution (below), not from a normal table.
- The raw mean departure in NDVI units is also kept (`d_<window>` band, and the "mean residual < −0.1" column in the area table) for plain-language reporting.

### 6. Threshold: −1.31, derived from the holdout (`FALSE_ALARM = 0.05`)
- The holdout model was fit on 2017–2021 and scored on the pre-war seasons spring 2022, autumn 2022 and spring 2023. These are 0.3–1.4 years past the fit end, similar to the 0.5–2.1 year gap for the post-war windows. Autumn 2023 is excluded because it falls in the war.
- −1.31 is the 5th percentile of the pooled no-war index, so it flags 5% of cropland in a normal season. False-alarm rate by season at −1.31: spring 2022 3.7%, autumn 2022 6.9%, spring 2023 4.3%. **The same threshold in the control area gives 4.8%, 3.8% and 4.2%**, so it carries over to independent fields.
- False-alarm rate at other thresholds: −1 gives 8.1%, −2 gives 2.1%, −3 gives 0.6%. The plan's −2 is valid but stricter. The table reports −1, −2 and −3 alongside −1.31.
- **The threshold was fixed before the post-war numbers were looked at against FAO and was not changed afterwards.**

### 7. Other choices
- `MIN_OBS = 3` clear observations per window, otherwise "not observed". This never applied in 2024–25.
- The plan's windows (Mar–May, Oct–Nov) were kept. **Gaza's winter crops peak in Jan–Feb, so Mar–May mostly sees the end of the season** (see field crop B). I tested a Jan–Feb window on the sample. Its no-war distribution is much wider (5% threshold = −2.97) and the control area false-alarm rate there is 18–24% in 2022–23. It is not a usable fix (see "Decisions for the project owner").
- Control area: WorldCover class-40 fields in Israel 8–20 km east of the fence (rectangle 34.62–34.80 E, 31.25–31.50 N), same climate, no strikes on this scale. Caveat: farming in parts of the western Negev was disrupted after 7 Oct 2023, so the control is not guaranteed clean.

## Holdout summary (chosen model: clamped trend, same-season robust spread)
`holdout_summary.png`, `holdout_summary.json`, `variants_summary.csv`
- Per-pixel RMSE, Jan 2022 – Sep 2023: median **0.105** NDVI (10th–90th percentile 0.062–0.218). In-sample fit RMSE (2017–2021) median 0.088.
- Per-pixel bias (observed − expected): median **+0.014**. 5th / 25th / 75th / 95th percentiles: −0.089 / −0.017 / +0.044 / +0.099.
- False-alarm rate at the −1.31 threshold: 5.0% pooled. Range 3.7–6.9% by season in Gaza and 3.8–4.8% in the control area.
- Reading: one-step errors (about 0.1 NDVI) are large compared with a crop's amplitude (0.3–0.7), which is why the index averages over a window and uses an empirical threshold. The median bias is small and positive: the baseline slightly under-predicts, which is conservative for damage.

## Results (measured)

Cropland mask 16,537 ha. Every hectare had at least 3 clear observations in every window. Full-resolution 10 m Earth Engine sums, `damaged_area_strip.csv`:

| window | index < −1.31 (5% false alarm) | index < −2 (2.1% false alarm) | mean NDVI shortfall > 0.1 |
|---|---|---|---|
| spring 2024 (Mar–May) | **5,788 ha, 35.0%** | 3,595 ha, 21.7% | 6,845 ha, 41.4% |
| autumn 2024 (Oct–Nov) | **9,665 ha, 58.4%** | 7,048 ha, 42.6% | 10,008 ha, 60.5% |
| spring 2025 | **6,647 ha, 40.2%** | 4,426 ha, 26.8% | 8,077 ha, 48.8% |
| autumn 2025 | **10,411 ha, 63.0%** | 7,995 ha, 48.3% | 10,706 ha, 64.7% |

Phrasing: "In autumn 2025, NDVI was more than 1.31 pre-war spreads below the seasonal expectation on 10,411 ha (63.0%) of cropland."

By WorldCover class (sample, ±1–1.5 points at 95%):
- Tree cover (class 10): 50.1%, 83.6%, 65.3%, 88.6%.
- Cropland (class 40): 25.7%, 42.9%, 24.1%, 47.2%.

Same index and threshold elsewhere (sample):
- **Control area: 17.0%, 9.2%, 8.2%, 10.0%**, against an expected 5%.
- Gaza land outside the mask (built-up, bare, grass): 37.5%, 44.0%, 38.2%, 52.7%.

Previews: `zmap_<window>.png`. Colours run from −6 (dark red) through 0 (white) to +4 (blue); grey is outside the mask. The autumn maps are 900 px wide; the spring maps are 600 px, because 900 px hit Earth Engine's memory limit.
- In autumn 2025 the largest negative departures are in the north and along the eastern side: east of Gaza City, Beit Hanoun and east of Deir al-Balah.
- A patch east of Rafah, by the southern border, shows positive departures, with NDVI above the pre-war expectation. Not investigated.

## Comparison with published figures

| FAO–UNOSAT | this index, nearest window (5% false alarm / at −2) |
|---|---|
| 57% (May 2024) | spring 2024: 35.0% / 21.7% |
| 67.6% (Sept 2024) | autumn 2024 (Oct–Nov): 58.4% / 42.6% |
| >80% (Apr 2025) | spring 2025: 40.2% / 26.8% |
| 86.1% (Jul 2025) | autumn 2025 (Oct–Nov): 63.0% / 48.3% |

Measured: the autumn figures are 9–23 points below FAO, and the spring figures are 22–40+ points below. Both series rise from 2024 to 2025. The windows do not match FAO's dates exactly, for example Oct–Nov against September or July.

Interpretation (not verified against FAO's method note; check it before writing this up):
1. **Spring windows see green vegetation on fields that are not farmed.** After winter rain, weeds and natural regrowth on abandoned fields push spring NDVI towards normal (field crop A had a green peak in spring 2024). In the dry autumn, unirrigated land stays bare, so autumn is the more informative season for this index. That fits the much smaller gap in autumn.
2. **The control area also departs in spring** (17% flagged in spring 2024, against 5% expected), so part of any spring signal is regional (rainfall, planting dates, or disruption in the western Negev) and not specific to Gaza.
3. **The index is conservative by design.** Rotating fields have wide spreads, the threshold allows 5% false alarms, and greenhouse loss is invisible or reads as a gain. FAO's maps also count land-use damage such as greenhouse destruction, cratering, vehicle tracks and earthworks, using very high-resolution imagery. A field can be damaged in that sense and still be green.
4. **The masks differ:** 16,537 ha of WorldCover against FAO's 15,053 ha baseline. Non-farm trees in class 10 are in my denominator.
5. Class 10 (trees) reaches 84–89% in autumn, above Yin et al.'s 64–70% for tree crops by Sept 2024. This may be because a fall in NDVI also captures unirrigated, stressed trees that were not destroyed, or non-orchard trees in the mask. To be checked against Yin's maps.

These are reasons for the gap. They were **not** used to adjust any setting.

## Not verified / not run
- **GeoTIFFs: not exported.** At 10 m the full computation takes about 2.5 minutes per window per request. A local download would need about 10 tiled requests per window, so I wrote the export as a Drive task (`export_geotiffs()`: int16 index × 100 plus observation counts, 8 bands, 10 m, EPSG:32636) and **did not start it**. Run `python 03_damage_baseline.py --export` to start it.
- `ee.Reducer.robustLinearRegression` was not tried. The fit is OLS, with robustness handled in the denominator.
- Earth Engine's percentile reducer and numpy's `np.percentile` interpolate differently, so z values can differ slightly between the sample and the full-resolution run. Coefficients are identical (self-check).
- The sample-based numbers (variants, control area, per-class splits) have a binomial standard error of about 0.9 points at n = 3,000. Spatial clustering makes the real uncertainty somewhat larger.
- The greenhouse picks were checked only on 10 m RGB.

## Decisions for the project owner
1. **Which season to headline.** The spring windows (Mar–May) come after the winter crop peak, are pushed towards normal by weed regrowth, and show a regional departure in the control area. A Jan–Feb window is noisier still. *Recommendation:* headline the autumn windows (58.4% in 2024 and 63.0% in 2025 at the 5% false-alarm rate), report spring as secondary with the control-area caveat, and state that FAO's definition of damage is broader than an NDVI shortfall.
2. **False-alarm level.** 5% (index < −1.31) or a stricter 2% (index < −2, matching the plan's −2)? *Recommendation:* keep 5% as the main figure and give the −2 figure as the strict lower bound. Do not choose either to get closer to FAO.
3. **Mask and greenhouses.** *Recommendation:* switch `cropland_mask()` to the Yin / FAO–UNOSAT baseline when it arrives, which removes non-farm trees and matches FAO's denominator. Report greenhouse damage from Yin's maps or a separate plastic/brightness index, not from this index, because the index cannot measure greenhouse loss.
