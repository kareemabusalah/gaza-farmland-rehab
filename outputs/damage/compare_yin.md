# Yin-style rule vs departure index and FAO-UNOSAT

Rule: harmonic NDVI (const, 2 harmonics, no trend; OLS) fitted on 2022-09-01 to 2023-10-01 (Sentinel-2 L2A, Cloud Score+ >= 0.6, one mosaic per date); damaged if observed NDVI <= 0.7 x predicted on 3 consecutive clear dates inside the window (predicted NDVI > 0.1). Not observed = fewer than 3 clear dates. Footprint = FAO-UNOSAT cropland layer (both classes) of the matched month, 10 m grid. Index = departure index z <= -1.31. All areas in ha, pixels 0.01 ha.

## Summary (% of footprint)

| window | Yin rule | index | FAO-UNOSAT | footprint not observed by Yin |
|---|---|---|---|---|
| spring2024 | 66.7 | 37.2 | 57.7 | 0.0 |
| autumn2024 | 71.7 | 63.6 | 75.0 | 0.0 |
| spring2025 | 82.7 | 44.9 | 83.3 | 0.0 |
| autumn2025 | 81.2 | 69.4 | 86.1 | 0.0 |

## spring2024 (FAO layer 2024-05-29, -2 d from window end)

Footprint 15,044 ha; Yin-observed 15,044 ha; Yin flags **66.7%** of observed footprint; index flags 37.2%; FAO-UNOSAT damaged 57.7%.

### vs index (pixels observed by both, 15,044 ha)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 5,250 ha | 4,785 ha |
| Yin not | 350 ha | 4,659 ha |

agreement 65.9%, Yin flags 93.7% of other-damaged, 52.3% of Yin-flagged also other-damaged

### vs FAO-UNOSAT damaged cropland (Yin-observed footprint)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 7,604 ha | 2,431 ha |
| Yin not | 1,079 ha | 3,931 ha |

agreement 76.7%, Yin flags 87.6% of other-damaged, 75.8% of Yin-flagged also other-damaged

## autumn2024 (FAO layer 2024-12-30, +30 d from window end)

Footprint 15,075 ha; Yin-observed 15,075 ha; Yin flags **71.7%** of observed footprint; index flags 63.6%; FAO-UNOSAT damaged 75.0%.

### vs index (pixels observed by both, 15,075 ha)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 8,697 ha | 2,112 ha |
| Yin not | 898 ha | 3,368 ha |

agreement 80.0%, Yin flags 90.6% of other-damaged, 80.5% of Yin-flagged also other-damaged

### vs FAO-UNOSAT damaged cropland (Yin-observed footprint)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 9,385 ha | 1,424 ha |
| Yin not | 1,926 ha | 2,340 ha |

agreement 77.8%, Yin flags 83.0% of other-damaged, 86.8% of Yin-flagged also other-damaged

## spring2025 (FAO layer 2025-04-29, -32 d from window end)

Footprint 15,075 ha; Yin-observed 15,075 ha; Yin flags **82.7%** of observed footprint; index flags 44.9%; FAO-UNOSAT damaged 83.3%.

### vs index (pixels observed by both, 15,075 ha)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 6,619 ha | 5,850 ha |
| Yin not | 155 ha | 2,451 ha |

agreement 60.2%, Yin flags 97.7% of other-damaged, 53.1% of Yin-flagged also other-damaged

### vs FAO-UNOSAT damaged cropland (Yin-observed footprint)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 11,226 ha | 1,243 ha |
| Yin not | 1,331 ha | 1,275 ha |

agreement 82.9%, Yin flags 89.4% of other-damaged, 90.0% of Yin-flagged also other-damaged

## autumn2025 (FAO layer 2025-07-28, -125 d from window end)

Footprint 15,075 ha; Yin-observed 15,075 ha; Yin flags **81.2%** of observed footprint; index flags 69.4%; FAO-UNOSAT damaged 86.1%.

### vs index (pixels observed by both, 15,075 ha)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 10,017 ha | 2,219 ha |
| Yin not | 451 ha | 2,389 ha |

agreement 82.3%, Yin flags 95.7% of other-damaged, 81.9% of Yin-flagged also other-damaged

### vs FAO-UNOSAT damaged cropland (Yin-observed footprint)
|  | other damaged | other not |
|---|---|---|
| Yin damaged | 11,072 ha | 1,164 ha |
| Yin not | 1,913 ha | 926 ha |

agreement 79.6%, Yin flags 85.3% of other-damaged, 90.5% of Yin-flagged also other-damaged
