# Where to Rehabilitate Gaza's Farmland

I mapped war damage to Gaza Strip cropland with free Sentinel-2, Sentinel-1 and Landsat data, classified what the land looks like now, and ranked damaged land for early rehabilitation.

![Rehabilitation ranking of damaged cropland, autumn 2025](outputs/final/fig2_ranking.png)

**[Explore the 223 priority sites on an interactive map](docs/priority_sites_points.geojson)**. GitHub draws the file as a map; click a marker for the site's size, orchard share and access. Orange markers are 25% or more cleared orchard.

For the full story page with the orchard toggle, clone the repo and run `python -m http.server -d docs`, then open http://localhost:8000.

*ECS 211 final project, Fall 2026.*

## Highlights

- By autumn 2025, **69% of the cropland footprint (10,434 ha)** sat below its pre-war vegetation expectation under a strict NDVI-only definition. FAO-UNOSAT puts the figure at 86%.
- **About 8,100 ha is bare soil and 5,900 ha is rubble or structures.** Roughly 970 ha still carries a crop or tree canopy.
- Of 8,374 ha of damaged land you could farm without clearance, **837 ha ranks in the top tenth** and **404 ha stays there under every weighting.**
- **Orchards covered 402 ha (48%) of that top tier.** Your choice between replanting trees and switching to annual crops moves the map more than any other assumption.
- Past recovery doesn't predict future recovery here. Regrowth during the ceasefire tracks weeds and rain, and farmers had little to do with it.

## Methods and skills

| Area | What I did | Result |
|---|---|---|
| **Time-series anomaly detection** | Fit a per-pixel harmonic regression to Sentinel-2 NDVI (2017 to 2023, 659 dates) and scored post-war seasons against a robust pre-war spread. Calibrated the threshold on a held-out pre-war season. | 69% of cropland flagged for autumn 2025; 86 to 91% overlap with FAO-UNOSAT |
| **Supervised classification** | Random forest vs gradient boosting on Sentinel-2 optical + Sentinel-1 SAR features, label confidence as sample weight | 3-class macro-F1 0.80; SAR adds 0.03 to 0.05 |
| **Honest validation** | Spatial block cross-validation (no neighbour leakage), a separate random area sample, Olofsson (2014) error-adjusted areas with 95% CIs | 86% agreement (kappa 0.75); 69% against my own blind labels, reported up front |
| **AI-assisted labelling** | An LLM labelled 1,100 points blind from image chips; two independent passes plus 100 hand labels measured its reliability | Inter-pass kappa 0.80; human-vs-model gap traced to one class boundary |
| **Survival analysis and causal checks** | Kaplan-Meier curves and Cox hazard ratios for 2014 recovery against placebo (non-conflict) years; control fields across the border | Hazard ratio 0.45; recovery model AUC 0.42, so I dropped prediction |
| **Multi-criteria decision analysis** | Weighted suitability in 1 ha blocks, ±50% weight perturbation, three alternative assumptions | Spearman 0.96 to 0.99; 404 ha robust core |
| **Geospatial engineering** | Google Earth Engine, rasterio, geopandas, PyQGIS; one shared 10 m UTM grid for every layer; OSM and HDX ingestion | 22 reproducible scripts, numbered in run order |

**Stack:** Python, Google Earth Engine, scikit-learn, lifelines, rasterio, geopandas, shapely, QGIS, Leaflet.

## The orchard question

I scored cleared orchards as land for **annual crops**, because the ranking targets early food production. Olive trees take 5 to 7 years to bear, and scoring that land for replanting gives a different map.

I used ESA WorldCover 2021 tree cover as the orchard proxy. Inside the 15,075 ha cropland footprint:

| | ha |
|---|---|
| Tree cover in the footprint (2021) | 5,192 |
| Ranked blocks that are mostly tree cover | 2,720 |
| ...with less than half their vegetation left (cleared orchard) | 2,498 |
| ...inside the baseline top decile | **402 (48% of 837)** |

Share of the baseline top decile that survives when I swap one assumption:

| Scenario | Top decile kept | Robust core kept (of 404 ha) |
|---|---|---|
| Baseline (weighted sum, 300 m exclusion, orchards as annual crops) | 100% | 404 ha |
| Limiting factor instead of weighted sum | 44% to 71% | 263 to 380 ha |
| Exclude the whole 1 km border band | 72% | 350 ha |
| **Set cleared orchards aside for replanting** | **52%** | **231 ha** |
| **Cut productivity credit by lost-orchard share** | **55%** | **275 ha** |
| All three alternatives together | 35% | 198 ha |

- The orchard assumption shifts the result more than the weighting method or the border buffer.
- **North Gaza** drops from 218 ha of top-decile land to 96 ha under the replant scenario, and to 6 ha with all three alternatives. **Deir al-Balah** ranks first in every scenario.
- **179 ha** stays in the top decile under the baseline, all nine weightings and each alternative on its own. Deir al-Balah holds 132 ha of it.
- `outputs/final/priority_sites.csv` gives each site's `cleared_orchard_pct`. At site 2, 19 ha near al-Musaddar, cleared orchard covers 35% of the area.

`21_assumption_alternatives.py` writes these numbers to `outputs/suitability/assumption_alternatives.txt`.

## Remote sensing and geopolitics

You can't read Gaza's farmland from spectra alone. Buffer zones, displacement, access lines and the definition of "damage" all shape what a pixel shows. Read the other way, the pixels give a dated, independent record of those forces. I needed optical and radar imagery, UN damage surveys, OCHA access layers, OpenStreetMap and Palestinian crop statistics to get an answer I trust. Any one of them alone would have misled me.

- **Access changes what NDVI means.** During the 2025-26 ceasefire, vegetation returned on 72% of damaged cropland that farmers probably couldn't reach, against 37% where they could. Weeds take over abandoned fields; farmers who come back clear and plough them. Rising NDVI here records displacement, so I left recovery out of the ranking.
- **Military lines draw the map.** OCHA's 300 m buffer from October 2023 removes 740 ha from the ranking. About 335 ha (40%) of top-tier land lies on the accessible side of a proxy for the June 2026 access line. North Gaza's best land has 5 accessible hectares. Nobody publishes the current line as GIS data, so I approximated it from the accessible shares that agencies report per governorate.
- **The definition decides the headline.** For autumn 2025 my index flags 69% of cropland, a rule in the style of Yin et al. (2025) flags 81%, FAO-UNOSAT reports 86% and Yin reports 91.7%. My comparison shows the definition drives most of that gap, and the 10 m resolution matters less. Quote a damage percentage and you should quote its definition with it.
- **Control fields keep the claim honest.** Fields 8 to 20 km east, inside Israel, show 8 to 17% flagged after October 2023 against 5% expected. Part of the signal has nothing to do with the war in Gaza, and without that control I would have blamed the war for all of it.
- **The 2014 record shows how slow recovery runs here.** Only 14.6% of patches damaged in 2014 recovered by the second season, against 25.5% and 30.6% in placebo years (hazard ratio 0.45). Half still sat below expected NDVI eight seasons later.
- **Food security needs the numbers.** If the 404 ha core grew open irrigated vegetables at PCBS 2010/11 yields, it would produce about 6,700 t a year. Planners can weigh that figure against clearance costs and access.
- **Satellites miss the decisive facts.** Unexploded ordnance, soil contamination, water supply and land tenure don't show up at 10 m. My rubble class lumps destroyed buildings, standing structures and military earthworks together. A pixel tells you a field went bare. It can't tell you who cleared it or why.
- **Politics shapes the data supply too.** Yin et al. don't release their maps for redistribution, the only access layer dates from October 2023, and the high-resolution reference imagery stops in January 2025.

## Study area and temporal scope

| | |
|---|---|
| Region | Gaza Strip, 5 governorates (OCHA COD-AB, adm1 `PS02`) |
| Bounding box | 34.219 to 34.568 E, 31.220 to 31.595 N |
| Analysis CRS | EPSG:32636 (WGS 84 / UTM 36N) |
| Grid | 10 m, 3350 x 4350 px, origin (615800, 3496800), int16, nodata -32768 |
| Cropland mask | FAO-UNOSAT footprint (FAO-PAL-015, July 2025), 15,075 ha |
| Pre-war baseline | Jan 2017 to Sep 2023 |
| Post-war windows | Spring and autumn 2024 and 2025 (autumn, Oct to Nov, gives the headline) |
| Past conflicts | 2014 (Landsat 8) and May 2021 |

## Data sources and sensors

This repo leaves out large rasters and downloaded vectors. The scripts read imagery through Google Earth Engine, and `02_download_data.py` fetches the vector data.

| Data | Earth Engine ID / source | Resolution | Use |
|---|---|---|---|
| Sentinel-2 L2A | `COPERNICUS/S2_SR_HARMONIZED` | 10 m | NDVI baseline, damage index, classifier features |
| Cloud Score+ | `GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED` | 10 m | cloud mask, `cs_cdf > 0.6` |
| Sentinel-1 GRD IW (VV+VH) | `COPERNICUS/S1_GRD`, relative orbit 160 | 10 m | radar change features 2022 to 2025 |
| Landsat 8/9 C2 L2 | `LANDSAT/LC08/C02/T1_L2`, `LANDSAT/LC09/C02/T1_L2` | 30 m | 2014 and 2021 conflict analysis |
| ESA WorldCover 2021 | `ESA/WorldCover/v200` | 10 m | orchard (tree cover) proxy |
| FAO-UNOSAT cropland and greenhouse damage | [HDX](https://data.humdata.org/) | vector | cropland mask, comparison, greenhouse class |
| UNOSAT building damage (11 Oct 2025) | [HDX](https://data.humdata.org/dataset/unosat-gaza-strip-comprehensive-damage-assessment-11-october-2025) | points | independent check on the rubble class |
| OCHA access-restricted areas (Oct 2023) | [HDX](https://data.humdata.org/dataset/gaza-strip-closed-and-access-restricted-areas) | vector | 300 m exclusion |
| OSM roads | Overpass API | vector | distance-to-road criterion |

From 2017 to 2025, Sentinel-2 captured 1,315 tiles on 659 dates, and 498 of those dates are clear over at least 80% of Gaza. `outputs/counts.md` has the full counts and `data/README.md` lists every source with its licence.

## Pipeline

```
Sentinel-2 NDVI (2017-2023)
   └─ per-pixel harmonic regression ─► expected NDVI
          └─ post-war residual / robust pre-war spread ─► damage index (flag < -1.31)      Step 1
S2 + S1 features + 1,100 labelled points
   └─ random forest, spatial block CV ─► intact / cleared-bare / rubble-structures         Step 2
          └─ Olofsson (2014) error-adjusted areas
2014 + 2021 conflicts vs placebo years ─► recovery not predictable (AUC 0.42)              Step 3
1 ha blocks: 0.35 condition + 0.25 productivity + 0.20 veg left + 0.20 road distance        Step 4
   ├─ rubble blocks ─► "clearance first"   ├─ OCHA 300 m band ─► excluded
   └─ ±50% weights + 3 alternative assumptions ─► robust core ─► priority sites
```

Run the scripts in number order, `01_counts.py` to `22_priority_sites.py`. `notes_step1.md` to `notes_step4.md` explain each step's method and decisions.

## Results

| Window | Below expectation | FAO-UNOSAT damaged |
|---|---|---|
| Autumn 2024 | 63.4% (9,556 ha) | 75.0% |
| Autumn 2025 | 69.2% (10,434 ha) | 86.1% |

| Class (autumn 2025) | Estimated ha (±95% CI) | User's acc. | Producer's acc. |
|---|---|---|---|
| Intact | 971 ± 299 | 65% | 87% |
| Cleared/bare | 8,100 ± 573 | 89% | 91% |
| Rubble/structures | 5,901 ± 586 | 87% | 81% |

| Governorate | Ranked ha | Top decile ha | Robust core ha |
|---|---|---|---|
| Deir al-Balah | 1,471 | 289 | 198 |
| North Gaza | 1,868 | 218 | 67 |
| Gaza | 1,754 | 201 | 84 |
| Khan Younis | 2,120 | 111 | 49 |
| Rafah | 1,160 | 20 | 6 |
| **Strip** | **8,374** | **837** | **404** |

Figures: `outputs/final/fig1_study_area.png`, `fig2_ranking.png`, `fig3_condition.png`, `fig4_priority_sites.png`.

## Limitations

- **An AI model made the labels.** Claude labelled all 1,100 condition points blind from image chips. The map matches those labels 86% of the time but matches my 100 independent labels only 69%. Most disagreements set bare soil against rubble, so the 4,383 ha "clearance first" figure probably runs high.
- "Bare" includes ordinary fallow. A 10 m pixel can't separate a fallow plot from a bulldozed one.
- WorldCover 2021 tree cover stands in for orchards. I had no mapped orchard layer.
- Nobody should start work on a top-ranked block before an ordnance survey.
- The ranking supports decisions and nobody has validated it. Access, clearance and politics decide what happens on the ground.

## Environment setup

```bash
conda env create -f environment.yml
conda activate gaza
earthengine authenticate
```

Set `EE_PROJECT` to your own Earth Engine project ID before running; `common.py` reads it, initialises `ee` and defines the Gaza boundary. Run `12_labelling_project.py` with QGIS's own Python (`python-qgis.bat` on Windows).

The repo carries no downloaded data or rasters. Run `02_download_data.py` for the vectors; the Earth Engine scripts rebuild the rasters.

Run scripts that read downloaded files in isolated mode: `python -I 03_damage_baseline.py`.

## Repository structure

```
gaza_project/
├── 01_counts.py ... 22_priority_sites.py   pipeline, numbered in run order
├── common.py                               Earth Engine init, grid, boundary
├── notes_step*.md, notes_regrowth.md       method notes and decisions per step
├── data/README.md                          data inventory (data not committed)
├── outputs/
│   ├── final/                              figures, priority_sites.csv/.gpkg, food_capacity.csv
│   ├── damage/  classify/  suitability/    per-step tables and figures
│   └── counts.md                           imagery availability
└── docs/                                   interactive map: sites.geojson + story page (index.html)
```

## Credits

Data: Copernicus Sentinel (ESA), USGS Landsat, ESA WorldCover, FAO-UNOSAT, UNOSAT, OCHA, © OpenStreetMap contributors (ODbL). The damage-rule comparison follows Yin et al. (2025); this repo doesn't redistribute their data.

## Licence

Code: MIT. Derived maps and tables build on CC BY-SA data from FAO-UNOSAT and UNOSAT, so they carry CC BY-SA 4.0.
