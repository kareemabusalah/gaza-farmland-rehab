# Gaza imagery counts (Gaza boundary = FAO GAUL, dates are UTC days)

## Dataset ID check

| id | exists | images_over_gaza | first | last | bands |
|---|---|---|---|---|---|
| COPERNICUS/S2_SR_HARMONIZED | yes | 1532 | 2015-08-20 | 2026-11-10 | B1,B2,B3,B4,B5,B6,B7,B8,B8A,B9,B11,B12,AOT,WVP,SCL,TCI_R,TCI_G,TCI_B,MSK_CLDPRB,MSK_SNWPRB,QA10,QA20,QA60,MSK_CLASSI_OPAQUE,MSK_CLASSI_CIRRUS,MSK_CLASSI_SNOW_ICE |
| GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED | yes | 1699 | 2015-08-20 | 2026-11-05 | cs,cs_cdf |
| COPERNICUS/S1_GRD | yes | 1799 | 2014-10-04 | 2026-11-09 | VV,VH,angle |
| LANDSAT/LC08/C02/T1_L2 | yes | 912 | 2013-04-03 | 2026-10-19 | SR_B1,SR_B2,SR_B3,SR_B4,SR_B5,SR_B6,SR_B7,SR_QA_AEROSOL,ST_B10,ST_ATRAN,ST_CDIST,ST_DRAD,ST_EMIS,ST_EMSD,ST_QA,ST_TRAD,ST_URAD,QA_PIXEL,QA_RADSAT |
| LANDSAT/LC09/C02/T1_L2 | yes | 327 | 2021-11-20 | 2026-10-27 | SR_B1,SR_B2,SR_B3,SR_B4,SR_B5,SR_B6,SR_B7,SR_QA_AEROSOL,ST_B10,ST_ATRAN,ST_CDIST,ST_DRAD,ST_EMIS,ST_EMSD,ST_QA,ST_TRAD,ST_URAD,QA_PIXEL,QA_RADSAT |
| NASA/HLS/HLSL30/v002 | yes | 1647 | 2013-04-22 | 2026-11-05 | B1,B2,B3,B4,B5,B6,B7,B9,B10,B11,Fmask,SZA,SAA,VZA,VAA |
| NASA/HLS/HLSS30/v002 | yes | 11774 | 2015-11-28 | 2026-11-02 | B1,B2,B3,B4,B5,B6,B7,B8,B8A,B9,B10,B11,B12,Fmask,SZA,SAA,VZA,VAA |
| GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL | yes | 9 | 2017-01-01 | 2025-01-01 | A00,A01,A02,A03,A04,A05,A06,A07,A08,A09,A10,A11,A12,A13,A14,A15,A16,A17,A18,A19,A20,A21,A22,A23,A24,A25,A26,A27,A28,A29,A30,A31,A32,A33,A34,A35,A36,A37,A38,A39,A40,A41,A42,A43,A44,A45,A46,A47,A48,A49,A50,A51,A52,A53,A54,A55,A56,A57,A58,A59,A60,A61,A62,A63 |
| ESA/WorldCover/v200 | yes | 1 | 2021-01-01 | 2021-01-01 | Map |
| WorldPop/GP/100m/pop | yes | 105 | 2000-01-01 | 2020-01-01 | population |

## Sentinel-2 L2A, 2017-2025 (clear = Cloud Score+ cs_cdf > 0.6 over >= 80% of Gaza at 100 m; same-day tiles mosaicked; uncovered area counts as not clear)

| year | tiles | dates | dates_clear80 |
|---|---|---|---|
| 2017 | 97 | 54 | 50 |
| 2018 | 143 | 71 | 51 |
| 2019 | 145 | 72 | 53 |
| 2020 | 148 | 74 | 52 |
| 2021 | 148 | 73 | 50 |
| 2022 | 142 | 71 | 52 |
| 2023 | 144 | 72 | 54 |
| 2024 | 146 | 71 | 56 |
| 2025 | 202 | 101 | 80 |
| total | 1315 | 659 | 498 |

## Sentinel-1 GRD IW VV+VH, 2022-2025

Total scenes 429, distinct dates 428

| orbitProperties_pass | scenes | dates |
|---|---|---|
| ASCENDING | 285 | 284 |
| DESCENDING | 144 | 144 |

| orbitProperties_pass | relativeOrbitNumber_start | scenes | dates |
|---|---|---|---|
| ASCENDING | 87 | 143 | 143 |
| ASCENDING | 160 | 142 | 141 |
| DESCENDING | 94 | 144 | 144 |

## Landsat 8 / 9 C2 L2, 2013-2025

First Landsat 8 scene over Gaza: 2013-04-03

### L8

| year | scenes | dates | scenes_cc_lt20 | dates_cc_lt20 |
|---|---|---|---|---|
| 2013 | 45 | 31 | 33 | 23 |
| 2014 | 69 | 46 | 52 | 37 |
| 2015 | 64 | 43 | 43 | 30 |
| 2016 | 68 | 46 | 49 | 34 |
| 2017 | 68 | 45 | 50 | 33 |
| 2018 | 67 | 44 | 51 | 35 |
| 2019 | 69 | 46 | 50 | 35 |
| 2020 | 68 | 45 | 50 | 35 |
| 2021 | 67 | 45 | 46 | 34 |
| 2022 | 68 | 46 | 52 | 34 |
| 2023 | 68 | 46 | 50 | 34 |
| 2024 | 68 | 45 | 60 | 41 |
| 2025 | 68 | 45 | 54 | 36 |
| total | 857 | 573 | 640 | 441 |

### L9

| year | scenes | dates | scenes_cc_lt20 | dates_cc_lt20 |
|---|---|---|---|---|
| 2021 | 5 | 3 | 2 | 2 |
| 2022 | 67 | 45 | 51 | 34 |
| 2023 | 69 | 46 | 48 | 32 |
| 2024 | 67 | 45 | 57 | 40 |
| 2025 | 67 | 45 | 51 | 35 |
| total | 275 | 184 | 209 | 143 |

