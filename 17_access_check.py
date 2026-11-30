"""(1) Is 06's dist_perim really distance to the nearest edge of the Strip (coast included)?
(2) Does the regrowth 'fails' result survive when strata use 09's land-border-only distance?"""
import importlib
import os
import sys

import geopandas as gpd
import numpy as np
import pandas as pd

PROJ = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PROJ)
os.chdir(PROJ)
s9 = importlib.import_module("09_suitability")
c5 = s9.c5
MARGIN = 300
OCT = {"North Gaza": 0.16, "Gaza": 0.46, "Deir Al-Balah": 0.75, "Khan Younis": 0.33, "Rafah": 0.12}

df = pd.read_csv(os.path.join(PROJ, "outputs", "regrowth", "pixel_table.csv"))
inp = s9.load_inputs()
from pyproj import Transformer  # noqa: E402
x, y = Transformer.from_crs(4326, 32636, always_xy=True).transform(df.lon.values, df.lat.values)
c = ((x - s9.X0) // 10).astype(int)
r = ((s9.Y0 - y) // 10).astype(int)
ok = (c >= 0) & (c < s9.W) & (r >= 0) & (r < s9.H)
print("points off the grid, dropped:", int((~ok).sum()), df[~ok].group.value_counts().to_dict())
df, r, c = df[ok].copy(), r[ok], c[ok]
df["d09"] = inp["d_border"][r, c]
gov = gpd.read_file(c5.GOV).to_crs(32636)
d_outline = s9.dist_m(c5.rast([gov.union_all().boundary]).astype(bool))   # any edge, coast included
df["d_any"] = d_outline[r, c]

big = (df.d09 - df.dist_perim) > 500
print("points where 09 distance exceeds 06 distance by > 500 m: %d of %d" % (big.sum(), len(df)))
print("  among them, median |06 dist - distance to nearest Strip edge incl. coast|: %.0f m" % (df.dist_perim - df.d_any)[big].abs().median())
print("  among them, share whose nearest edge is NOT the land border (d_any < d09 - 500): %.2f" % (df.d_any < df.d09 - 500)[big].mean())
print("  all points: corr(06 dist, any-edge dist) %.3f vs corr(06 dist, land-border dist) %.3f" %
      (np.corrcoef(df.dist_perim, df.d_any)[0, 1], np.corrcoef(df.dist_perim, df.d09)[0, 1]))
print("  by governorate (n big):", df[big].gov.value_counts().to_dict())

# (2) redo 06's access_strata with d09, same shares, same margin
cal = pd.read_csv(os.path.join(PROJ, "outputs", "regrowth", "access_calibration.csv")).set_index("gov")
foot = df[df.fao_jul25.notna() & (df.group == "crop")]


def strata(dcol):
    t_oct = {g: np.quantile(foot[foot.gov == g][dcol], 1 - s) for g, s in OCT.items()}
    t_jun = {g: np.quantile(foot[foot.gov == g][dcol], 1 - cal.loc[g, "share_jun26_scaled"]) for g in OCT}
    to, tj, dd = df.gov.map(t_oct), df.gov.map(t_jun), df[dcol]
    st = np.select([dd > tj + MARGIN, (dd > to + MARGIN) & (dd < tj - MARGIN), dd < to - MARGIN],
                   ["accessible", "lost access 2026", "not accessible"], "uncertain")
    return np.where(dd.isna() | df.gov.isna(), "unknown", st)


df["st06"], df["st09"] = strata("dist_perim"), strata("d09")
assert (df.st06 == df.stratum).mean() > 0.999, "could not reproduce 06's strata: %.3f" % (df.st06 == df.stratum).mean()
ar = df[(df.group == "crop") & (df.atrisk == 1)]
print("\nat-risk cropland points:", len(ar))
print(pd.crosstab(ar.st06, ar.st09, margins=True).to_string())
rows = []
for name, col in [("06 distance (as in notes_regrowth)", "st06"), ("09 land-border distance", "st09")]:
    row = {"strata from": name}
    for st in ["accessible", "not accessible"]:
        g = ar[ar[col] == st]
        row[f"n {st}"] = len(g)
        row[f"veg_return {st}"] = round(g.veg_return.mean(), 3)
        row[f"summer_return {st}"] = round(g.summer_return.mean(), 3)
    rows.append(row)
print(pd.DataFrame(rows).T.to_string(header=False))
moved = ar[(ar.st06 == "not accessible") & (ar.st09 == "accessible")]
print("\nmoved from 'not accessible' to 'accessible': n=%d, veg_return %.3f, by gov %s" %
      (len(moved), moved.veg_return.mean(), moved.gov.value_counts().to_dict()))
