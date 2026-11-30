"""Final report figures and the food-capacity table, from rasters already on disk.
Run: python -I 19_final_figures.py   (writes outputs\\final\\)"""
import importlib
import os
import sys

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
f7 = importlib.import_module("07_features")
c5 = f7.c5
H, W, X0, Y0 = f7.H, f7.W, f7.X0, f7.Y0
EXT = (X0, X0 + W * 10, Y0 - H * 10, Y0)
OUT = os.path.join(HERE, "outputs", "final")
SUIT = os.path.join(HERE, "outputs", "suitability")
os.makedirs(OUT, exist_ok=True)

gov = gpd.read_file(c5.GOV).to_crs(32636)
buf = gpd.read_file(os.path.join(HERE, "data", "ocha_access", "buffers4",
                                 "Closed_and_access_restricted_areas_GazaStrip_cleaned4.shp")).to_crs(32636)
fp = f7.footprint()[0]


def rd(path):
    with rasterio.open(path) as s:
        return s.read(1)


def layer(ax, mask, colour):
    ax.imshow(np.where(mask, 1.0, np.nan), extent=EXT, cmap=ListedColormap([colour]), interpolation="nearest", vmin=0, vmax=1)


def frame(ax, title, labels=True):
    gov.boundary.plot(ax=ax, color="k", linewidth=0.6)
    if labels:
        for _, g in gov.iterrows():
            p = g.geometry.representative_point()
            ax.annotate(g.adm2_name, (p.x, p.y), xytext=(p.x + 9000, p.y - 4000), fontsize=7,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="0.4"))
    x0, y0 = EXT[1] - 7500, EXT[2] + 1500
    ax.plot([x0, x0 + 5000], [y0, y0], "k", lw=3)
    ax.text(x0 + 2500, y0 + 500, "5 km", ha="center", fontsize=7)
    ax.annotate("", (x0 + 2500, y0 + 6500), xytext=(x0 + 2500, y0 + 3000), arrowprops=dict(arrowstyle="->", lw=1))
    ax.text(x0 + 2500, y0 + 6700, "N", ha="center", fontsize=9)
    ax.set(xlim=EXT[:2], ylim=EXT[2:], xticks=[], yticks=[], xlabel="", ylabel="", title=title)
    ax.set_aspect("equal")


# ---- figure 1: study area
fig, ax = plt.subplots(figsize=(6, 7.5))
buf[buf.BUFF_DIST == 1000].plot(ax=ax, color="#fdd49e", linewidth=0)
buf[buf.BUFF_DIST == 300].plot(ax=ax, color="#d7301f", linewidth=0)
layer(ax, fp, "#41ab5d")
frame(ax, "Study area: Gaza Strip cropland footprint")
ax.legend(handles=[Patch(color="#41ab5d", label="Cropland footprint (FAO-UNOSAT, 15,075 ha)"),
                   Patch(color="#d7301f", label="OCHA access-restricted band, 300 m (Oct 2023)"),
                   Patch(color="#fdd49e", label="OCHA band, 300-1000 m (Oct 2023)"),
                   plt.Line2D([], [], color="k", lw=0.6, label="Governorate boundary")],
          loc="upper left", fontsize=7, frameon=True)
fig.text(0.01, 0.01, "EPSG:32636, 10 m grid. Sources: FAO-UNOSAT (Jul 2025), OCHA (Oct 2023).", fontsize=6)
fig.savefig(os.path.join(OUT, "fig1_study_area.png"), dpi=250, bbox_inches="tight")
plt.close(fig)

# ---- figure 2: rehabilitation ranking
st = rd(os.path.join(SUIT, "strata.tif"))
top = rd(os.path.join(SUIT, "top_decile.tif")) == 1
cnt = rd(os.path.join(SUIT, "robust_top_decile_count.tif"))
core = top & (cnt == 9)
fig, ax = plt.subplots(figsize=(6, 7.5))
for mask, col in [(st == 1, "#d9d9d9"), (st == 2, "#fdae6b"), (st == 4, "#636363"), (top, "#6baed6"), (core, "#08306b")]:
    layer(ax, mask, col)
frame(ax, "Rehabilitation ranking of damaged cropland (1 ha blocks)")
ha = lambda m: f"{m.sum() / 100:,.0f} ha"  # noqa: E731
ax.legend(handles=[Patch(color="#08306b", label=f"Top decile under all 9 weight settings ({ha(core)})"),
                   Patch(color="#6baed6", label=f"Top decile, baseline weights only ({ha(top & ~core)})"),
                   Patch(color="#d9d9d9", label=f"Other ranked land ({ha((st == 1) & ~top)})"),
                   Patch(color="#fdae6b", label=f"Clearance first: rubble/structures ({ha(st == 2)})"),
                   Patch(color="#636363", label=f"Excluded: OCHA 300 m band ({ha(st == 4)})")],
          loc="upper left", fontsize=7, frameon=True)
fig.text(0.01, 0.01, "Score = 0.35 condition + 0.25 pre-war productivity + 0.20 vegetation remaining + 0.20 road access. "
         "Assumes access restored; ordnance not mapped.", fontsize=6)
fig.savefig(os.path.join(OUT, "fig2_ranking.png"), dpi=250, bbox_inches="tight")
plt.close(fig)

# ---- figure 3: land condition
cl = rd(os.path.join(HERE, "outputs", "classify", "condition.tif"))
fig, ax = plt.subplots(figsize=(6, 7.5))
CC = [("#2ca02c", "Vegetated (intact)"), ("#d8b365", "Bare soil (cleared or fallow)"), ("#d62728", "Rubble / structures"), ("#1f77b4", "Greenhouse")]
for k, (col, _) in enumerate(CC):
    layer(ax, fp & (cl == k), col)
frame(ax, "Land condition of the cropland footprint, autumn 2025")
ax.legend(handles=[Patch(color=c, label=f"{n} ({ha(fp & (cl == k))})") for k, (c, n) in enumerate(CC)],
          loc="upper left", fontsize=7, frameon=True)
fig.text(0.01, 0.01, "Random forest on Sentinel-2 and Sentinel-1 features; greenhouses from FAO points. Mapped areas, not error-adjusted.", fontsize=6)
fig.savefig(os.path.join(OUT, "fig3_condition.png"), dpi=250, bbox_inches="tight")
plt.close(fig)

# ---- food capacity: top-tier ha x PCBS 2010/11 Gaza yields (references_found.md section 8), order of magnitude only
blk = pd.read_csv(os.path.join(SUIT, "blocks_ranked.csv"))
high = blk.footprint_ha[blk.top_decile].sum()
low = core.sum() / 100
YIELD = {"vegetables, open irrigated": 16.7, "field crops (mostly rainfed)": 3.2, "olives (bearing)": 6.6}  # t/ha
food = pd.DataFrame([{"crop (if all top-tier land grew it)": k, "yield t/ha (PCBS 2010/11)": y,
                      f"t/yr on robust core ({low:.0f} ha)": round(low * y, -2),
                      f"t/yr on full top decile ({high:.0f} ha)": round(high * y, -2)} for k, y in YIELD.items()])
food.to_csv(os.path.join(OUT, "food_capacity.csv"), index=False)
strip = pd.read_csv(os.path.join(SUIT, "ranking_by_governorate.csv")).set_index("governorate").loc["Strip"]
assert abs(high - strip.top_decile_ha) < 1 and abs(low - strip.robust_top_ha_all9) < 1, (high, low)
print(food.to_string(index=False))
print("robust-count values:", np.unique(cnt[top]))
