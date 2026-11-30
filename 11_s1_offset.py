"""Sentinel-1A vs 1C radiometric offset on relative orbit 160 (ascending), Sep-Nov 2025, and the 2022 (1A only) reference.
Per-image mean VV/VH (dB) over stable targets outside Gaza and over Gaza cropland; writes outputs/features/s1_offset.md.
Run: python 11_s1_offset.py
"""
import os

import numpy as np
import pandas as pd

from common import ee, GAZA_GEOM

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "features")
ORBIT, SCALE = 160, 50
PERIODS = {2022: ("2022-09-01", "2022-12-01"), 2025: ("2025-09-01", "2025-12-01")}
wc = ee.ImageCollection("ESA/WorldCover/v200").first().select("Map")
# target name -> (mask image, region); outside targets: built-up around Ashkelon/Sderot (north), bare sand/desert (SW, Sinai side)
TARGETS = {
    "builtup_north (WorldCover 50, 34.45-34.80E 31.55-31.70N)": (wc.eq(50), ee.Geometry.Rectangle([34.45, 31.55, 34.80, 31.70])),
    "bare_southwest (WorldCover 60, 34.20-34.45E 30.95-31.15N)": (wc.eq(60), ee.Geometry.Rectangle([34.20, 30.95, 34.45, 31.15])),
    "gaza_cropland (WorldCover 40 inside Gaza)": (wc.eq(40), GAZA_GEOM),
}


def per_image(year, mask, region):
    a, b = PERIODS[year]
    col = (ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(GAZA_GEOM).filterDate(a, b)
           .filter(ee.Filter.eq("instrumentMode", "IW")).filter(ee.Filter.eq("relativeOrbitNumber_start", ORBIT))
           .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
           .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))

    def f(img):
        s = img.select(["VV", "VH"]).updateMask(mask)
        r = s.reduceRegion(ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True), region, SCALE, maxPixels=1e10)
        return ee.Feature(None, r.set("date", img.date().format("YYYY-MM-dd")).set("plat", img.get("platform_number")))

    return [x["properties"] for x in col.map(f).getInfo()["features"]]


rows = []
for tname, (mask, region) in TARGETS.items():
    for y in PERIODS:
        for p in per_image(y, mask, region):
            rows.append({"target": tname, "year": y, **{k: p.get(k) for k in ["date", "plat", "VV_mean", "VH_mean", "VV_count"]}})
df = pd.DataFrame(rows).dropna()
df = df[df.VV_count > 500]  # image really covers the target
# slices of the same date/platform -> one scene (pixel-weighted mean)
sc = (df.assign(w=df.VV_count, VVw=df.VV_mean * df.VV_count, VHw=df.VH_mean * df.VV_count)
        .groupby(["target", "year", "date", "plat"], as_index=False).agg(w=("w", "sum"), VVw=("VVw", "sum"), VHw=("VHw", "sum")))
sc["VV"], sc["VH"] = sc.VVw / sc.w, sc.VHw / sc.w
sc.to_csv(os.path.join(OUT, "s1_offset_scenes.csv"), index=False)

md = ["# Sentinel-1A vs 1C offset, relative orbit 160 ascending, GRD IW (dB, as shipped in COPERNICUS/S1_GRD)\n",
      "Per scene (one date and platform; slices pixel-weighted) mean over the target mask, scale 50 m. Mean and SD are across scenes. "
      "Windows 2022-09-01..2022-11-30 (1A only) and 2025-09-01..2025-11-30 (1A + 1C).\n",
      "## Scenes per group\n", sc.groupby(["target", "year", "plat"]).size().rename("scenes").to_frame().to_string(), ""]
res = []
for t in TARGETS:
    s25, s22 = sc[(sc.target == t) & (sc.year == 2025)], sc[(sc.target == t) & (sc.year == 2022)]
    a, c, a22 = s25[s25.plat == "A"], s25[s25.plat == "C"], s22[s22.plat == "A"]
    for pol in ["VV", "VH"]:
        d = c[pol].mean() - a[pol].mean()
        se = np.sqrt(c[pol].var(ddof=1) / len(c) + a[pol].var(ddof=1) / len(a))
        res.append({"target": t, "pol": pol, "1A mean": a[pol].mean(), "1A sd": a[pol].std(), "n1A": len(a),
                    "1C mean": c[pol].mean(), "1C sd": c[pol].std(), "n1C": len(c),
                    "1C-1A (dB)": d, "SE": se, "2022 1A mean": a22[pol].mean(), "2022 1A sd": a22[pol].std(),
                    "2025(1A)-2022(1A)": a[pol].mean() - a22[pol].mean(), "2025(all)-2022": s25[pol].mean() - a22[pol].mean()})
r = pd.DataFrame(res).round(3)
md += ["## Results\n", r.T.to_string(header=False), ""]
open(os.path.join(OUT, "s1_offset.md"), "w").write("\n".join(md))
print("\n".join(md))
