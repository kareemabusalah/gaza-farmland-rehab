# Comparison with FAO-UNOSAT cropland damage

Footprint = union of both FAO-UNOSAT classes in the matched monthly layer. Index threshold -1.315 (holdout), and -2. 'Observed' = footprint pixels with >= 3 clear observations. Pixels are 10 m, 0.01 ha, EPSG:32636. Agreement, not accuracy: both products are satellite estimates.

## Layer-to-window matching (layer closest to the last day of the window)

```
    window window_end                                           layer layer_date  gap_days
spring2024 2024-05-31 Cropland_Damage_NDVI_Gaza_DA_2017_2024_20240529 2024-05-29        -2
autumn2024 2024-11-30 Cropland_Damage_NDVI_Gaza_DA_2017_2024_20241230 2024-12-30        30
spring2025 2025-05-31 Cropland_Damage_NDVI_Gaza_DA_2017_2025_20250429 2025-04-29       -32
autumn2025 2025-11-30 Cropland_Damage_NDVI_Gaza_DA_2017_2025_20250728 2025-07-28      -125
```

## Footprint areas (ha)

```
    window  footprint_ha  observed_ha  footprint_ha_outside_gov
spring2024       15044.2      15044.2                      14.1
autumn2024       15075.5      15075.5                       0.0
spring2025       15075.5      15075.5                       0.0
autumn2025       15075.5      15075.5                       0.0
```

## Per governorate and Strip-wide

```
    window           governorate  observed_ha  idx_ha_z<-1.31  idx_pct_z<-1.31  idx_ha_z<-2.00  idx_pct_z<-2.00  fao_damaged_ha  fao_damaged_pct
spring2024            North Gaza       3127.6           999.0             31.9           627.6             20.1          2149.6             68.7
spring2024                  Gaza       3155.2          1366.3             43.3          1032.2             32.7          1955.6             62.0
spring2024         Deir Al-Balah       2583.0           920.3             35.6           585.3             22.7          1285.2             49.8
spring2024           Khan Younis       4206.6          1699.5             40.4          1068.6             25.4          2345.1             55.7
spring2024                 Rafah       1957.8           574.3             29.3           253.4             12.9           947.3             48.4
spring2024 Strip (all footprint)      15044.2          5562.2             37.0          3569.7             23.7          8659.6             57.7
autumn2024            North Gaza       3133.2          2079.7             66.4          1563.6             49.9          2635.4             84.1
autumn2024                  Gaza       3162.6          2301.2             72.8          1929.8             61.0          2541.5             80.4
autumn2024         Deir Al-Balah       2592.2          1821.0             70.2          1359.9             52.5          1941.4             74.9
autumn2024           Khan Younis       4222.7          2273.9             53.8          1574.7             37.3          2888.4             68.4
autumn2024                 Rafah       1964.8          1080.3             55.0           680.6             34.6          1304.7             66.4
autumn2024 Strip (all footprint)      15075.5          9556.0             63.4          7108.6             47.2         11288.4             75.0
spring2025            North Gaza       3133.2          1626.4             51.9          1150.2             36.7          2841.7             90.7
spring2025                  Gaza       3162.6          1658.3             52.4          1183.5             37.4          2806.2             88.7
spring2025         Deir Al-Balah       2592.2          1288.8             49.7           862.9             33.3          2147.2             82.8
spring2025           Khan Younis       4222.7          1530.8             36.3          1011.9             24.0          3261.8             77.2
spring2025                 Rafah       1964.8           630.8             32.1           408.9             20.8          1500.3             76.4
spring2025 Strip (all footprint)      15075.5          6735.0             44.7          4617.4             30.6         12532.3             83.3
autumn2025            North Gaza       3133.2          2376.3             75.8          1894.2             60.5          2930.2             93.5
autumn2025                  Gaza       3162.6          2417.4             76.4          2041.2             64.5          2874.8             90.9
autumn2025         Deir Al-Balah       2592.2          1916.4             73.9          1523.0             58.8          2183.6             84.2
autumn2025           Khan Younis       4222.7          2560.6             60.6          1982.4             46.9          3445.9             81.6
autumn2025                 Rafah       1964.8          1163.6             59.2           822.1             41.8          1550.5             78.9
autumn2025 Strip (all footprint)      15075.5         10434.3             69.2          8262.9             54.8         12957.7             86.1
```

## Pixel-level agreement inside the footprint (ha)

```
    window  threshold  fao_layer  ha_both_damaged  ha_only_FAO_UNOSAT  ha_only_this_index  ha_neither  ha_total  overall_agreement_pct  pct_of_FAO_damaged_flagged_by_index  pct_of_index_flagged_also_FAO_damaged
spring2024       -1.3 2024-05-29           4519.8              4163.0              1042.4      5319.0   15044.2                   65.4                                 52.1                                   81.3
spring2024       -2.0 2024-05-29           3152.8              5530.0               416.9      5944.4   15044.2                   60.5                                 36.3                                   88.3
autumn2024       -1.3 2024-12-30           8248.3              3063.1              1307.7      2456.4   15075.5                   71.0                                 72.9                                   86.3
autumn2024       -2.0 2024-12-30           6500.0              4811.4               608.7      3155.4   15075.5                   64.0                                 57.5                                   91.4
spring2025       -1.3 2025-04-29           6408.0              6149.1               327.0      2191.3   15075.5                   57.0                                 51.0                                   95.1
spring2025       -2.0 2025-04-29           4486.6              8070.6               130.8      2387.5   15075.5                   45.6                                 35.7                                   97.2
autumn2025       -1.3 2025-07-28           9467.5              3517.6               966.8      1123.6   15075.5                   70.3                                 72.9                                   90.7
autumn2025       -2.0 2025-07-28           7675.8              5309.2               587.1      1503.3   15075.5                   60.9                                 59.1                                   92.9
```

## Consistency check on the WorldCover mask (rasters vs damaged_area_strip.csv)

```
    window    quantity  rasters_ha  ee_csv_ha  diff_pct
spring2024  ha z<-1.31     5788.30     5788.5     -0.00
spring2024  ha z<-2.00     3582.98     3594.6     -0.32
spring2024     mask ha    16548.33    16537.5      0.07
spring2024 observed ha    16548.33    16537.5      0.07
autumn2024  ha z<-1.31     9665.02     9664.6      0.00
autumn2024  ha z<-2.00     7030.93     7048.0     -0.24
autumn2024     mask ha    16548.33    16537.5      0.07
autumn2024 observed ha    16548.33    16537.5      0.07
spring2025  ha z<-1.31     6647.51     6647.5      0.00
spring2025  ha z<-2.00     4412.47     4425.6     -0.30
spring2025     mask ha    16548.33    16537.5      0.07
spring2025 observed ha    16548.33    16537.5      0.07
autumn2025  ha z<-1.31    10411.21    10410.9      0.00
autumn2025  ha z<-2.00     7979.06     7994.6     -0.19
autumn2025     mask ha    16548.33    16537.5      0.07
autumn2025 observed ha    16548.33    16537.5      0.07
```
