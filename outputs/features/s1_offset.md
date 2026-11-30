# Sentinel-1A vs 1C offset, relative orbit 160 ascending, GRD IW (dB, as shipped in COPERNICUS/S1_GRD)

Per scene (one date and platform; slices pixel-weighted) mean over the target mask, scale 50 m. Mean and SD are across scenes. Windows 2022-09-01..2022-11-30 (1A only) and 2025-09-01..2025-11-30 (1A + 1C).

## Scenes per group

                                                                     scenes
target                                                    year plat        
bare_southwest (WorldCover 60, 34.20-34.45E 30.95-31.15N) 2022 A          8
                                                          2025 A          7
                                                               C          8
builtup_north (WorldCover 50, 34.45-34.80E 31.55-31.70N)  2022 A          8
                                                          2025 A          7
                                                               C          8
gaza_cropland (WorldCover 40 inside Gaza)                 2022 A          8
                                                          2025 A          7
                                                               C          8

## Results

target             builtup_north (WorldCover 50, 34.45-34.80E 31.55-31.70N)  builtup_north (WorldCover 50, 34.45-34.80E 31.55-31.70N)  bare_southwest (WorldCover 60, 34.20-34.45E 30.95-31.15N)  bare_southwest (WorldCover 60, 34.20-34.45E 30.95-31.15N)  gaza_cropland (WorldCover 40 inside Gaza)  gaza_cropland (WorldCover 40 inside Gaza)
pol                                                                      VV                                                        VH                                                         VV                                                         VH                                         VV                                         VH
1A mean                                                              -8.598                                                   -15.413                                                     -23.07                                                    -32.161                                    -13.865                                    -21.545
1A sd                                                                 0.133                                                     0.144                                                      0.056                                                      0.043                                       0.17                                      0.251
n1A                                                                       7                                                         7                                                          7                                                          7                                          7                                          7
1C mean                                                               -8.56                                                   -15.677                                                    -23.295                                                    -33.055                                    -13.933                                    -21.878
1C sd                                                                 0.158                                                     0.167                                                      0.113                                                      0.442                                      0.162                                      0.258
n1C                                                                       8                                                         8                                                          8                                                          8                                          8                                          8
1C-1A (dB)                                                            0.038                                                    -0.264                                                     -0.225                                                     -0.894                                     -0.068                                     -0.333
SE                                                                    0.075                                                      0.08                                                      0.045                                                      0.157                                      0.086                                      0.131
2022 1A mean                                                         -8.774                                                   -15.639                                                    -21.857                                                    -29.274                                    -12.653                                    -19.898
2022 1A sd                                                            0.257                                                     0.131                                                      0.292                                                      0.198                                      0.303                                      0.267
2025(1A)-2022(1A)                                                     0.176                                                     0.225                                                     -1.213                                                     -2.888                                     -1.212                                     -1.647
2025(all)-2022                                                        0.196                                                     0.085                                                     -1.333                                                     -3.365                                     -1.248                                     -1.824

## Reading

- Targets: built-up (WorldCover 50) north of Gaza around Ashkelon/Sderot, and bare ground (WorldCover 60) south-west on the Sinai side, both on the same orbit-160 scenes as Gaza; plus Gaza cropland (WorldCover 40) for the 2022-to-2025 change. Same relative orbit, same pass direction, so geometry is the same for 1A and 1C.
- Caveat 1: 1A and 1C scenes are on different dates (about 12 days apart, alternating), so the 1C-1A difference also contains date-to-date surface change (soil moisture, rain). The within-group SD (0.1-0.3 dB) shows how much scenes of one platform vary; the SE of the difference is given in the table.
- Caveat 2: bare-desert VH is -32 to -33 dB, near the S1 noise floor, and the 2022 to 2025 change there (-1.2 dB VV, -2.9 dB VH, 1A against 1A) means that target is not stable (sand moisture, wind-roughened surface, or noise). Do not use it as the offset estimate. Built-up is the best target: it is bright, far from the noise floor, and moved only +0.2 dB between 2022 and 2025 (1A-only).
- Not checked: the S1 GRD in Earth Engine is not terrain-corrected; no separate calibration check against corner reflectors; platform labels come from the `platform_number` property.
