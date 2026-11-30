"""What happens to the ranking if each of its three assumptions is swapped for the alternative?
  1. weighted sum          -> limiting factor (two forms)
  2. 300 m exclusion       -> whole OCHA 1 km band excluded
  3. cleared orchard = land for annual crops -> orchard to replant (two forms)
Reads outputs\\suitability\\blocks_ranked.csv (the adopted run); changes nothing there.
Orchard proxy: ESA WorldCover 2021 class 10 (tree cover) inside the cropland footprint, downloaded once.
Run: python -I 21_assumption_alternatives.py   (writes outputs\\suitability\\assumption_alternatives.txt / .csv)"""
import importlib
import os
import sys

import numpy as np
import pandas as pd
import rasterio
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
s9 = importlib.import_module("09_suitability")
c5 = s9.c5
SUIT = os.path.join(HERE, "outputs", "suitability")
W = s9.WEIGHTS
GOVS = ["North Gaza", "Gaza", "Deir Al-Balah", "Khan Younis", "Rafah"]


def worldcover():
    from common import ee
    img = lambda reg: ee.ImageCollection("ESA/WorldCover/v200").first().unmask(0).toUint8()  # noqa: E731
    with rasterio.open(c5.mosaic("worldcover_class", c5.tile_boxes(), img, "uint8", 1, ["Map"], 255)) as s:
        return s.read(1)


b = pd.read_csv(os.path.join(SUIT, "blocks_ranked.csv"))
area = b.footprint_ha.to_numpy()
crit = {k: b[k].to_numpy() for k in W}
base = s9.score(crit, W)
assert np.allclose(base, b.score), "blocks_ranked.csv does not match the weights in 09_suitability.py"
top0 = b.top_decile.to_numpy()
core = (b.n_weight_scenarios_top_decile == 9).to_numpy()

fp = s9.f7.footprint()[0]
wc = worldcover()
tree_share = (s9.bsum(fp & (wc == 10)) / np.maximum(s9.bsum(fp), 1))[b.block_row, b.block_col]
lost = tree_share * (1 - crit["veg_remaining"])          # share of the block that is orchard with its vegetation gone
replant = (tree_share >= 0.5) & (crit["veg_remaining"] < 0.5)

rest = s9.score({k: v for k, v in crit.items() if k != "condition"}, {k: v for k, v in W.items() if k != "condition"})
keep_all = np.ones(len(b), bool)
scen = {
    "baseline (weighted sum, 300 m, annual crops)": (base, keep_all),
    "1a limiting factor: min of the four criteria": (np.minimum.reduce(list(crit.values())), keep_all),
    "1b limiting factor: min(condition, weighted rest)": (np.minimum(crit["condition"], rest), keep_all),
    "2  exclude the whole 1 km band": (base, ~b.in_ocha_1km_band.to_numpy()),
    "3a replant: cleared-orchard blocks set aside": (base, ~replant),
    "3b replant: productivity credit cut by lost-orchard share": (s9.score({**crit, "productivity": crit["productivity"] * (1 - lost)}, W), keep_all),
    "all three alternatives (1b + 2 + 3a)": (np.minimum(crit["condition"], rest), ~b.in_ocha_1km_band.to_numpy() & ~replant),
}

lines = [f"ranked blocks {len(b)}, {area.sum():,.0f} ha; baseline top decile {area[top0].sum():,.0f} ha; robust core {area[core].sum():,.0f} ha",
         f"WorldCover tree cover inside the footprint: {(fp & (wc == 10)).sum() / 100:,.0f} ha of {fp.sum() / 100:,.0f}; "
         f"ranked blocks that are mostly tree cover: {area[tree_share >= 0.5].sum():,.0f} ha; "
         f"of those with under half their vegetation left ('replant' blocks): {area[replant].sum():,.0f} ha "
         f"({area[replant & top0].sum():,.0f} ha of them in the baseline top decile)", ""]
rows, tops = [], {}
for name, (s, keep) in scen.items():
    top = np.zeros(len(b), bool)
    top[np.nonzero(keep)[0][s9.top_decile(s[keep], area[keep])]] = True
    tops[name] = top
    row = {"scenario": name, "ranked ha": area[keep].sum(), "top decile ha": area[top].sum(),
           "baseline top decile kept %": 100 * area[top & top0].sum() / area[top0].sum(),
           "robust core kept ha": area[top & core].sum(), "Spearman vs baseline": spearmanr(s[keep], base[keep])[0]}
    row.update({g: area[top & (b.governorate == g).to_numpy()].sum() for g in GOVS})
    row["accessible (proxy) ha"] = area[top & b.accessible_jun26_proxy.to_numpy()].sum()
    rows.append(row)
tab = pd.DataFrame(rows).set_index("scenario")
tab.round(3).to_csv(os.path.join(SUIT, "assumption_alternatives.csv"))
lines.append(tab.round(0).astype(int, errors="ignore").T.to_string())
single = [k for k in scen if k[0] in "123"]
every = np.logical_and.reduce([tops[k] for k in single])
lines += ["", f"top decile under the baseline AND every single alternative (1a, 1b, 2, 3a, 3b): {area[every & top0].sum():,.0f} ha; "
              f"of the robust core: {area[every & core].sum():,.0f} ha",
          "  by governorate: " + ", ".join(f"{g} {area[every & core & (b.governorate == g).to_numpy()].sum():.0f}" for g in GOVS)]
pd.DataFrame({"block_row": b.block_row, "block_col": b.block_col, "tree_share_2021": tree_share.round(3), "cleared_orchard": replant,
              "top_decile_every_alternative": every & top0}).to_csv(os.path.join(SUIT, "blocks_alternatives.csv"), index=False)
text = "\n".join(lines)
print(text)
open(os.path.join(SUIT, "assumption_alternatives.txt"), "w", encoding="utf-8").write(text + "\n")
