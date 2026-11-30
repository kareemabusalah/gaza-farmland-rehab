# Data inventory (downloaded 2026-11-12)

Reproduce with `gaza_project/02_download_data.py` (HDX downloads, governorate extract), and `python 02_download_data.py osm` (OSM, needs the governorates file first).
Zips were deleted after extraction to save space; re-running the script re-downloads them. Archives were only unzipped (with a path-traversal check), never executed.
"Verified" = read with geopandas on 2026-11-12. "Inferred" = not confirmed from documentation.

## Summary table

| Source | URL | Licence | Local path | Contents | Caveats |
|---|---|---|---|---|---|
| Yin et al. (2025) repo | https://github.com/hyinhe/Gaza | none stated in repo; PDF says "data should not be distributed without permission from Dr. He Yin" | `yin2025/repo/` | PNG overview map, 4 PDFs (paper + 3 update reports), README. **No GIS data (no rasters, no vectors).** | See section below. Not usable as pixel-level validation without contacting the author. |
| OCHA COD-AB State of Palestine | https://data.humdata.org/dataset/cod-ab-pse | CC BY-IGO | `boundaries/pse_admin_boundaries.shp/` (full), `boundaries/gaza_governorates.gpkg` (5 Gaza governorates, EPSG:4326) | admin0-2 + lines. Gaza = adm1 `PS02`; admin2 `PS0255` North Gaza, `PS0260` Gaza, `PS0265` Deir Al-Balah, `PS0270` Khan Younis, `PS0275` Rafah. Bounds 34.219-34.568 E, 31.220-31.595 N. | Verified. Uses OCHA's boundary, so the strip outline may differ slightly from other sources. |
| UNOSAT-FAO cropland damage (NDVI-based) | HDX packages `unosat-fao-gaza-strip-cropland-damage-assessment-{june-2024,july-2024,august-2024,december-2024,july-2025}`, `...-analysis-september-2024` | CC BY-SA | `unosat_cropland/FAO-PAL-0xx_*` (one folder per release) | Monthly cumulative layers, see below. | Heavily dissolved (2 features per layer). Sept-2024 package is mislabelled, see below. |
| UNOSAT-FAO greenhouse damage, Dec 2024 | HDX `unosat-fao-gaza-strip-greenhouse-comprehensive-damage-assessment-december-2024` | CC BY-SA | `unosat_cropland/FAO-PAL-013_UNOSAT_Greenhouse_CDA_GDB_23December2024/` | 8,872 greenhouse points | Point layer, not areas. |
| UNOSAT Comprehensive Damage Assessment, 11 Oct 2025 (latest found) | https://data.humdata.org/dataset/unosat-gaza-strip-comprehensive-damage-assessment-11-october-2025 | CC BY-SA | `unosat_cda/OCHA-CBPF-OPT-031_..._GDB/UNOSAT_GazaStrip_CDA_11October2025.gdb` | 198,308 building damage points with 14 epochs | See below. |
| UNOSAT 2014 Gaza (Operation Protective Edge) | HDX, 17 packages all pointing to one bundle `https://unosat-maps.web.cern.ch/unosat-maps/PS/CE20140715PSE/CE20140715PSE.{shp,gdb}.zip` | HDX says "Other" | `unosat_2014/ce20140715pse.{shp,gdb}/` | Damage points, damaged-agriculture polygons, Landsat-8 cropland polygons | Includes agriculture. See below. |
| UNOSAT 2021 Gaza (May 2021) | https://data.humdata.org/dataset/damage-assessment-in-north-gaza-as-of-20-may-2021 | CC BY-SA | `unosat_2021/` | 3 point layers of damage sites | Structures only, no agriculture. See below. |
| OSM roads and water | Overpass API (overpass-api.de), bbox 31.2-31.62 N, 34.2-34.6 E, clipped to the 5 governorates | ODbL (c) OpenStreetMap contributors | `osm/roads.gpkg`, `osm/water.gpkg`, plus raw Overpass JSON | roads 15,683 lines; water 139 features | Queried 2026-11-12 so reflects current OSM, not pre-war. Used Overpass rather than a Geofabrik extract. |
| OCHA closed / access-restricted areas | https://data.humdata.org/dataset/gaza-strip-closed-and-access-restricted-areas | CC BY | `ocha_access/buffers4/` | 3 buffer polygons, 100 m / 300 m / 1000 m | Dated 17 Oct 2023 (the early-war buffer). Not a current evacuation-order layer. |
| OCHA humanitarian access (closures 2022) | https://data.humdata.org/dataset/state-of-palestine-humanitarian-access | not checked | `ocha_access/closures_2022.gdb` | checkpoints, road gates, road blocks, linear closures | Pre-war (2022). |

## 1. Yin et al. (2025): what the repo actually contains

Shallow clone, 1 commit (2026-11-11, "Revise author and contact details in README"). Files:

- `Damage_all.png` (7.6 MB): a map image (not georeferenced).
- `Evaluating war-induced damage ... SkySat imagery.pdf` (18 MB): the published paper.
- `New_assessment_until_Jan_2025.pdf`, `New_assessment_until_May_2025.pdf`, `New_assessment_until_Aug_2025.pdf.pdf`: update reports with map figures and summary percentages. The Aug 2025 one is two pages of a UNEP report (pp. 17-18) quoting Yin's 10 Aug 2025 numbers.
- `README.md`.

**No GeoTIFFs, shapefiles, GeoJSON or links to Zenodo/Drive.** Nothing external is linked from the README. The paper's Data Availability statement could not be read (ScienceDirect returned 403), so whether data are released elsewhere is unverified.

Licence: the May 2025 PDF says "The data should not be distributed without obtaining permission from Dr. He Yin". The README asks for a specific citation and a PDF of any published maps. Do not redistribute.

Numbers stated in the documents (copy these as validation targets):
- May 2025 report (3 m PlanetScope, 7 Oct 2023 to 30 May 2025): four classes (annual crops, tree crops, woody vegetation, fallow/grassland). Overall map accuracy 91-94%. 20 random 3x3 m samples per class. Damaged: annual crops 71-98%, tree crops 90-94%, woody 78-98%, fallow/grass 78-98% (ranges, not point estimates).
- UNEP report quoting Yin, as of 10 Aug 2025: 91.7% (14,090 ha) of cropland damaged; tree crops 97.1% (9,423 ha); annual crops 82.4% (4,667 ha); shrubs 95.1% (984 ha); grass/fallow 89.0% (2,820 ha). Footnote there compares with UNOSAT 86.1% (12,962 ha) as of 28 Jul 2025. Yin's baseline cropland is therefore about 15,370 ha (inferred, 14,090 / 0.917).
- Earlier paper result quoted by UNEP: 64-70% of tree crops damaged as of Sep 2024. Pre-war, 32% of Gaza land was agriculture (Yin et al. 2025).
- Baseline is a Random Forest land-use map from pre-war PlanetScope, following Yin et al. 2020. Greenhouses were mapped separately in the 2025 paper (from the README); the update PDFs cover vegetation classes only.

So the repo gives area totals and cartographic figures, not maps you can overlay. The only way to get the maps is to ask Dr. Yin (README gives an email; contact details were changed in the last commit).

## 2. UNOSAT-FAO cropland (verified)

Each release is a file geodatabase (EPSG:9707, WGS84 + EGM96 height) with one layer per month, named `Cropland_Damage_NDVI_Gaza_DA_<baseline years>_<YYYYMMDD>`. Every layer has **2 multipart features** with `Class` in {`Damaged cropland`, `Non-affected cropland`} and `Area_km2` (some also `ClassMonth`). Layers are cumulative (damaged area grows over time).

- Method (from the layer names; inferred, not read from documentation): NDVI anomaly against a multi-year baseline (2017-2023 or 2018-2024 etc).
- The July 2025 geodatabase (`FAO-PAL-015`) is the most complete: monthly layers from 2023-10-27 to 2025-07-28 (some months missing, e.g. no Nov 2024 or Jan 2025 or May-Jun 2025). Latest layer `..._20250728`: damaged 129.58 km2, non-affected 20.89 km2, total 150.47 km2 (86.1% damaged, matching the 86.1% quoted in the UNEP report).
- Earlier layers: 2023-10-27 damaged 10.17 km2 (total 150.0 km2); 2024-06-28 damaged 94.12 km2.
- **Pre-war cropland baseline:** there is no separate baseline layer. The union of the two classes in any layer is the baseline cropland footprint (about 150 km2), and it is the same extent across layers of one release (checked only for areas above). It is a vector footprint from the NDVI method and is not a crop-type map (no tree vs annual split).
- Because layers are dissolved there are no per-field attributes, dates of damage per polygon, or crop types. Per-pixel damage timing has to be derived by differencing monthly layers.
- **Mislabelled package:** HDX `unosat-fao-gaza-strip-cropland-damage-analysis-september-2024` actually serves `UNOSAT_CE20231007PSE_Gaza_Governorate_DA_20231015_GDB_v2.zip`, i.e. the October 2023 Gaza Governorate building assessment, not cropland. It is saved in `unosat_cropland/UNOSAT_CE20231007PSE_Gaza_Governorate_DA_20231015_GDB_v2/`. The Sept 2024 cropland layer is inside the Dec 2024 and Jul 2025 releases instead.
- The June, July and August 2024 releases are earlier snapshots that overlap the later ones; they are kept but the July 2025 release supersedes them for time series (the Dec 2024 release holds 2023-10 to 2024-12).
- Also on HDX but not downloaded: UNOSAT agricultural damage assessments Nov 2023 - Apr 2024 (older, coarser series) and a "1 km stretch from the Armistice Demarcation Line" agricultural analysis (Apr 2024). The Dec 2024 / Jul 2025 releases cover these months.
- The btaa.org catalogue link in the project plan is a library mirror of the same UNOSAT-FAO layers (not opened).

## 3. UNOSAT building damage (verified)

`Damage_Sites_GazaStrip_20251011`: Point Z, EPSG:9707, 198,308 points. Fields `SiteID`, then for each of 14 epochs (suffix none, `_2` ... `_14`) `SensorDate`, `SensorID`, `ConfidenceID`, `Main_Damage_Site_Class`, `Damage_Status`. Epoch dates: 2023-10-15, 2023-11-07, 2023-11-26, 2024-01-06/07, 2024-02-29, 2024-03-31/04-01, 2024-05-03, 2024-07-06, 2024-09-03/06, 2024-12-01, 2025-02-25, 2025-04-04, 2025-07-08, 2025-10-11 (plus 66 sites at 2025-09-22). `Grouped_Damage_Classes` is 1 for every row.
Class codes: 1 Destroyed, 2 Severe, 3 Moderate, 4 Possible damage are matched to the 2014 shapefile labels (same numbering, so inferred for 2025). 6 (likely No visible damage) and 11 (unknown, 2,167 sites from May 2024 on) are NOT verified; check the UNOSAT legend. Counts in the final epoch: class 1 = 123,464, 3 = 33,857, 4 = 21,669, 2 = 17,116, 11 = 2,167, 6 = 35.
Points are building locations, not footprints. Join to Microsoft footprints for rubble labels. Other releases (Sep 2024, Dec 2024, Jul 2025, Sep 2025 governorate) exist on HDX; this one already contains all earlier epochs.

## 4. UNOSAT 2014 and 2021 conflicts (exactly what exists)

**2014 (Operation Protective Edge), event code CE20140715PSE.** HDX has 17 packages (dated 12 Jul to 26 Sep 2014: regional damage assessments, Gaza city, Beit Hanun, Beit Lahia, Rafah, Khuza'a, density maps, education and health facilities, "damage to agricultural fields", "damage to agricultural areas and greenhouses" and a 2009 vs 2014 density comparison). Every one links to the same two files, so one bundle was downloaded (shapefiles and a geodatabase). It contains (verified):

| Layer | Type, n | Dates | Notes |
|---|---|---|---|
| `Gaza_Strip_Damage_Sites_Final_Update3` | Point, 22,745 | 2014-07-25, 08-01, 08-14, 08-27, 08-28 | Destroyed 6,769; Severe 3,565; Moderate 4,938; Impact crater (damage to field) 7,369; crater (road) 104. Probably supersedes Update1 (inferred from name and dates) |
| `Gaza_Strip_Damage_Sites_Final_Update1` | Point, 12,457 | 2014-07-25, 08-01 | Earlier version |
| `Damaged_Agricultural_Areas` | Polygon, 5,593 | 2014-08-14 | All labelled "Possible Damage" |
| `Vegetation_L8_20140707`, `Vegetation_L8_20140730` | Polygon, 1,594 and 1,111 | 2014-07-07, 07-30 | Landsat-8 cropland polygons (`Land_Class` = Croplands); pre/during-war cropland extent |
| `Gaza_Strip_Damage_Analysis_Final_Update1` | Polygon, 1 | 2014-08-01 | Analysis extent |
| `Damage_Analysis_Schools` | Point, 413 | Aug 2014 | |

CRS: gdb in EPSG:9707 (damage) and EPSG:4326; shapefiles EPSG:4326. **Agricultural damage is included** (polygons plus crater-in-field points). Note the `Land_Cover` layer in the gdb is empty. Thematic duplicates exist: `Vegetation_L8_20140707_1` in the shp folder duplicates the layer with numeric class codes.
Not downloaded: the separate HDX 2014 "Gaza Damage Assessment 2014: UNOSAT Satellite Derived Geospatial Analysis" package listing (same bundle, inferred from identical URLs for the others; not opened).

**2021 (May 2021 escalation), event CE20210515PSE.** One HDX package (also "North Gaza as of 20 May 2021"). Verified layers: `Damage_Site_20210520_6` (942 points; dates 2021-05-16 and 05-20), `Damage_Site_20210528` (1,312 points; adds 05-28), `Damage_Site_20210520` (179 points), plus a shapefile copy with an added `desc_` field. Point damage sites only, classes 1-5, 7, 11; **no agricultural layers**. The title says North Gaza but the points cover the Strip (not checked per governorate). I did not find a UNOSAT 2021 agriculture or cropland product on HDX.
No UNOSAT product for 2008-09, 2012 or 2018-19 was searched (2014 package mentions a 2009 vs 2014 density comparison but that layer is in the same bundle only as part of the 2014 files, not verified separately).

## 5. OSM (verified)

- `osm/roads.gpkg`: layer `roads`, 15,683 features (LineString/MultiLineString), EPSG:4326. Key field `highway`: residential 7,066, service 3,718, track 2,647, unclassified 705, tertiary 632, secondary 341, path 239, footway 139, construction 139, primary 10. 3 ways carry `damage=destroyed`. About 100 other tag columns; sparse.
- `osm/water.gpkg`: 139 features (138 points, 1 line), EPSG:4326. `man_made`: water_well 49, wastewater_plant 7, water_tower 6, reservoir_covered 5, water_tap 4, pumping_station 3; `amenity=drinking_water` 63; `natural=spring` 2; `waterway=weir` 2. **No desalination plants are tagged in OSM** within the Strip (the query asked for `desalination` and `man_made~desalin`).
- Closed ways (tanks, plants) were reduced to centre points. Tag columns that differ only by case (e.g. FIXME / fixme) were de-duplicated, keeping the first.
- OSM completeness in Gaza is uneven and a snapshot of 2026-11-12, so roads may include post-war edits and many destroyed roads.

## 6. Access restrictions (verified)

- `ocha_access/buffers4/Closed_and_access_restricted_areas_GazaStrip_cleaned4.shp`: 3 polygons, EPSG:32636, field `BUFF_DIST` (100, 300, 1000 m). HDX dataset date 2023-10-17. This is the pre-war style access-restricted area (buffer along the fence), not a current IDF/OCHA evacuation-order layer.
- `ocha_access/closures_2022.gdb`: `checkpoints` (77), `RoadGates` (165), `PartialCheckpoints_RoadBlocks_Earthmounds` (325), `LinearClosures` (78); EPSG:32636. West Bank and Gaza, 2022; not applicable to current status.
- **Not found:** an HDX GIS layer of evacuation orders or the post-2023 "yellow line" / military-controlled zone. Searches tried: HDX "gaza evacuation orders", "gaza buffer OR restricted OR access", org `ocha-opt` Gaza listing. Only `escalations-in-gaza-response-prioritization` (Google Sheet, not GIS) turned up. The UNOSAT 2024 "1 km stretch from the Armistice Demarcation Line" layers (agri and CDA) are the nearest equivalent and were not downloaded. UNOSAT's cropland accessibility figures (e.g. 8.6% accessible, Aug 2025, quoted in UNEP report) come from presentations not found as GIS on HDX.

## Not found / not downloaded

- Yin et al. map rasters (see section 1).
- Evacuation-order / current restricted-zone GIS (see section 6).
- Desalination plant locations (none in OSM; HDX search "gaza desalination" returned nothing). HDX WASH cluster dataset `gaza-strip-joint-wash-assessment-findings` is an XLSX, not GIS, not downloaded.
- UNMAS UXO contamination data (HDX search returned nothing).
- 2014 / 2021 products other than those listed above.
