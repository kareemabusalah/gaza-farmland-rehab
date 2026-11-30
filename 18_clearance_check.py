"""Check on the 'clearance first' stratum (717 ha with the proxy, 4,383 ha with the classifier).
(1) How much of classifier class 2 (rubble/structures) is near a UNOSAT destroyed/severe building point,
    an independent source? (2) How the stratum changes with the block-majority threshold.
Run: python -I 18_clearance_check.py   (writes outputs\\suitability\\clearance_check.txt)"""
import importlib
import os
import sys

import numpy as np
import pandas as pd
import rasterio

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
s9 = importlib.import_module("09_suitability")

inp = s9.load_inputs()
fp = inp["fp"]
with rasterio.open(os.path.join(HERE, "outputs", "classify", "condition.tif")) as s:
    cl = s.read(1)
lines = []


def say(*a):
    lines.append(" ".join(str(x) for x in a))
    print(lines[-1], flush=True)


names = {0: "intact", 1: "cleared/bare", 2: "rubble/structures", 3: "greenhouse"}
say("(1) classifier class vs distance to nearest UNOSAT destroyed/severe building point (footprint pixels)")
rows = []
for k, n in names.items():
    m = fp & (cl == k)
    d = inp["d_bld"][m]
    rows.append({"class": n, "ha": m.sum() / 100, "within 20 m": (d <= 20).mean(), "within 50 m": (d <= 50).mean(),
                 "within 100 m": (d <= 100).mean(), "beyond 200 m": (d > 200).mean(), "median m": np.median(d)})
say(pd.DataFrame(rows).round(2).to_string(index=False))
near = fp & (inp["d_bld"] <= 20)
say("footprint within 20 m of such a point: %.0f ha, of which mapped class 2: %.0f%%" % (near.sum() / 100, 100 * (cl[near] == 2).mean()))

say("\n(2) block-majority threshold for 'clearance first' (class 2 share of footprint pixels in the 1 ha block)")
nfp = s9.bsum(fp)
keep = nfp >= s9.MIN_FP_PX
damaged = fp & (inp["dam"] | (inp["z"] < s9.THR))
base = keep & (s9.bsum(damaged) / np.maximum(nfp, 1) >= 0.5) & ~(s9.bsum(fp & inp["in300"]) / np.maximum(nfp, 1) >= 0.5)
sh2 = s9.bsum(fp & (cl == 2)) / np.maximum(nfp, 1)
has_bld = s9.bsum(fp & (inp["d_bld"] <= 0)) > 0          # a destroyed/severe building point inside the block
rows = []
for t in (0.5, 0.6, 0.7, 0.8, 0.9):
    cf = base & (sh2 >= t)
    rows.append({"threshold": t, "clearance first ha": nfp[cf].sum() / 100, "ranked ha": nfp[base & ~cf].sum() / 100,
                 "share of those blocks with a UNOSAT building point": has_bld[cf].mean(),
                 "share with one within 100 m": (s9.bmean(inp["d_bld"], fp)[cf] <= 100).mean()})
say(pd.DataFrame(rows).round(2).to_string(index=False))
say("(ranked ha at 0.5 differs slightly from the run because the 1-block greenhouse stratum is ignored here)")
say("class 2 share inside ranked blocks at 0.5 (mean): %.2f" % sh2[base & (sh2 < 0.5)].mean())

with open(os.path.join(HERE, "outputs", "suitability", "clearance_check.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
