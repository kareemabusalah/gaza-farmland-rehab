"""Turn the robust core of the ranking into named sites with coordinates.
A site = robust-core blocks (top decile under all 9 weight settings) that touch each other (edge or corner). Needs 21_assumption_alternatives.py to have run (blocks_alternatives.csv).
Place names: OpenStreetMap place nodes (one Overpass request, cached in data\\osm\\places_overpass_raw.json).
Run: python -I 22_priority_sites.py
Writes outputs\\final\\priority_sites.csv, priority_sites.gpkg, fig4_priority_sites.png"""
import importlib
import json
import os
import sys

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import requests  # noqa: E402
from pyproj import Transformer  # noqa: E402
from scipy import ndimage  # noqa: E402
from shapely.geometry import box  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
f7 = importlib.import_module("07_features")
c5 = f7.c5
X0, Y0, W, H = f7.X0, f7.Y0, f7.W, f7.H
SUIT = os.path.join(HERE, "outputs", "suitability")
OUT = os.path.join(HERE, "outputs", "final")
MIN_HA = 3.0          # sites smaller than this are listed in the CSV but not numbered on the map
TO_LL = Transformer.from_crs(32636, 4326, always_xy=True)
TO_UTM = Transformer.from_crs(4326, 32636, always_xy=True)


def places():
    raw = os.path.join(HERE, "data", "osm", "places_overpass_raw.json")
    if not os.path.exists(raw):
        q = '[out:json][timeout:120];node["place"~"^(city|town|village|suburb|neighbourhood|quarter|hamlet)$"](31.2,34.2,31.62,34.6);out;'
        for url in ("https://overpass-api.de/api/interpreter", "https://overpass.private.coffee/api/interpreter",
                    "https://overpass.kumi.systems/api/interpreter") * 2:
            try:
                r = requests.post(url, data={"data": q}, headers={"User-Agent": "gis-coursework-script"}, timeout=60)
            except requests.RequestException as e:
                print("  overpass failed:", url, type(e).__name__, flush=True)
                continue
            if r.ok and r.content.lstrip().startswith(b"{"):
                open(raw, "wb").write(r.content)
                break
            print("  overpass failed:", url, r.status_code, flush=True)
        else:
            raise SystemExit("no Overpass server answered; rerun later (nothing was written)")
    rows = []
    for e in json.load(open(raw, encoding="utf8"))["elements"]:
        t = e.get("tags", {})
        name = t.get("name:en") or t.get("int_name")
        if name:
            x, y = TO_UTM.transform(e["lon"], e["lat"])
            rows.append({"name": name, "place": t.get("place"), "x": x, "y": y})
    p = pd.DataFrame(rows)
    gov = gpd.read_file(c5.GOV).to_crs(32636).union_all().buffer(200)
    return p[gpd.points_from_xy(p.x, p.y).within(gov)].reset_index(drop=True)


def compass(dx, dy):
    return ["E", "NE", "N", "NW", "W", "SW", "S", "SE"][int(((np.degrees(np.arctan2(dy, dx)) + 22.5) % 360) // 45)]


b = pd.read_csv(os.path.join(SUIT, "blocks_ranked.csv")).merge(
    pd.read_csv(os.path.join(SUIT, "blocks_alternatives.csv")), on=["block_row", "block_col"], validate="1:1")
core = b[b.n_weight_scenarios_top_decile == 9].copy()
grid = np.zeros((H // 10, W // 10), bool)
grid[core.block_row, core.block_col] = True
lab, n = ndimage.label(grid, structure=np.ones((3, 3)))   # touching blocks only (edge or corner): compact patches
core["site_raw"] = lab[core.block_row, core.block_col]

pl = places()
rows, geoms = [], []
for sid, g in core.groupby("site_raw"):
    a = g.footprint_ha.to_numpy()
    cx, cy = np.average(g.x_centre, weights=a), np.average(g.y_centre, weights=a)
    lon, lat = TO_LL.transform(cx, cy)
    d = np.hypot(pl.x - cx, pl.y - cy)
    k = d.idxmin()
    rows.append({"governorate": g.governorate.mode()[0], "lat": round(lat, 5), "lon": round(lon, 5),
                 "core_ha": a.sum(), "strict_core_ha": a[g.top_decile_every_alternative].sum(), "blocks": len(g),
                 "mean_score": np.average(g.score, weights=a),
                 "accessible_pct": 100 * a[g.accessible_jun26_proxy].sum() / a.sum(),
                 "in_1km_band_pct": 100 * a[g.in_ocha_1km_band].sum() / a.sum(),
                 "cleared_orchard_pct": 100 * a[g.cleared_orchard].sum() / a.sum(),
                 "productivity": np.average(g.productivity, weights=a), "veg_remaining": np.average(g.veg_remaining, weights=a),
                 "nearest_place": pl.name[k], "place_type": pl.place[k], "place_km": d[k] / 1000,
                 "direction_from_place": compass(cx - pl.x[k], cy - pl.y[k]),
                 "extent_m": f"{(g.block_col.max() - g.block_col.min() + 1) * 100} x {(g.block_row.max() - g.block_row.min() + 1) * 100}",
                 "x_utm36n": round(cx), "y_utm36n": round(cy),
                 "maps_link": f"https://www.google.com/maps/@{lat:.5f},{lon:.5f},16z/data=!3m1!1e3"})
    geoms.append(unary_union([box(X0 + c * 100, Y0 - (r + 1) * 100, X0 + (c + 1) * 100, Y0 - r * 100)
                              for r, c in zip(g.block_row, g.block_col)]))
s = gpd.GeoDataFrame(rows, geometry=geoms, crs=32636).sort_values(["strict_core_ha", "core_ha"], ascending=False).reset_index(drop=True)
s.insert(0, "site", s.index + 1)
assert abs(s.core_ha.sum() - core.footprint_ha.sum()) < 1e-6
num = s.select_dtypes("float").columns.difference(["lat", "lon"])   # keep 5 decimals (about 1 m) on the coordinates
s[num] = s[num].round(2)
s.to_file(os.path.join(OUT, "priority_sites.gpkg"), driver="GPKG")
s.drop(columns="geometry").to_csv(os.path.join(OUT, "priority_sites.csv"), index=False)

big = s[s.core_ha >= MIN_HA]
print(f"robust core {s.core_ha.sum():.0f} ha in {len(s)} sites; {len(big)} sites of at least {MIN_HA:.0f} ha hold {big.core_ha.sum():.0f} ha "
      f"({big.strict_core_ha.sum():.0f} ha strict core); place names used: {len(pl)}")
cols = ["site", "governorate", "lat", "lon", "core_ha", "strict_core_ha", "accessible_pct", "in_1km_band_pct", "cleared_orchard_pct",
        "nearest_place", "place_km", "direction_from_place", "extent_m"]
pd.set_option("display.width", 250)
print(big[cols].head(15).round({"lat": 4, "lon": 4, "core_ha": 1, "strict_core_ha": 1, "accessible_pct": 0, "in_1km_band_pct": 0,
                                "cleared_orchard_pct": 0, "place_km": 1}).to_string(index=False))
print("\nby governorate, sites >= %.0f ha:" % MIN_HA)
print(big.groupby("governorate").agg(sites=("site", "size"), core_ha=("core_ha", "sum"), strict_core_ha=("strict_core_ha", "sum")).round(0).to_string())

# ---- map
gov = gpd.read_file(c5.GOV).to_crs(32636)
fig, ax = plt.subplots(figsize=(6.5, 8))
gov.boundary.plot(ax=ax, color="k", linewidth=0.6)
s.plot(ax=ax, color="#9ecae1", linewidth=0)
big.plot(ax=ax, color="#08306b", linewidth=0)
for _, r in big.head(12).iterrows():
    ax.annotate(str(r.site), (r.x_utm36n, r.y_utm36n), xytext=(r.x_utm36n - 3500, r.y_utm36n + 2500), fontsize=8, weight="bold",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.3"))
for _, r in pl[pl.place.isin(["city", "town"])].iterrows():
    ax.plot(r.x, r.y, "o", ms=2.5, color="0.4")
    ax.annotate(r["name"], (r.x, r.y), xytext=(3, 3), textcoords="offset points", fontsize=6, color="0.3")
ax.set(xlim=(X0, X0 + W * 10), ylim=(Y0 - H * 10, Y0), xticks=[], yticks=[], xlabel="", ylabel="",
       title="Priority sites: robust core of the rehabilitation ranking")
ax.set_aspect("equal")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#08306b", label=f"Sites of at least {MIN_HA:.0f} ha ({big.core_ha.sum():.0f} ha, numbered by rank)"),
                   plt.Rectangle((0, 0), 1, 1, color="#9ecae1", label=f"Smaller robust-core patches ({s.core_ha.sum() - big.core_ha.sum():.0f} ha)")],
          loc="upper left", fontsize=7)
fig.text(0.01, 0.01, "Sites = top-decile blocks under all 9 weight settings, grouped where they touch. Place names: OpenStreetMap.", fontsize=6)
fig.savefig(os.path.join(OUT, "fig4_priority_sites.png"), dpi=250, bbox_inches="tight")
