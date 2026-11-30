"""Week 1: verify EE dataset IDs and recount imagery on the real Gaza boundary."""
import os
import pandas as pd
from common import ee, GAZA_GEOM

def _to_md(self, index=True):  # tabulate is not installed
    df = self.reset_index() if index else self
    h = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(h) + " |", "|" + "---|" * len(h)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


pd.DataFrame.to_markdown = _to_md

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
os.makedirs(OUT, exist_ok=True)
rows = []  # (section, item, value)
md = []


def add(sec, item, val):
    rows.append((sec, item, val))


def times(coll, *props):
    """Pull time_start (ms) plus props client-side as a DataFrame."""
    d = coll.aggregate_array("system:time_start").getInfo()
    df = pd.DataFrame({"t": pd.to_datetime(d, unit="ms")})
    for p in props:
        df[p] = coll.aggregate_array(p).getInfo()
    df["date"] = df["t"].dt.strftime("%Y-%m-%d")
    df["year"] = df["t"].dt.year
    return df


# ---- 1. ID check ----
ids = ["COPERNICUS/S2_SR_HARMONIZED", "GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED", "COPERNICUS/S1_GRD",
       "LANDSAT/LC08/C02/T1_L2", "LANDSAT/LC09/C02/T1_L2", "NASA/HLS/HLSL30/v002", "NASA/HLS/HLSS30/v002",
       "GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL", "ESA/WorldCover/v200", "WorldPop/GP/100m/pop"]
id_rows = []
for i in ids:
    try:
        c = ee.ImageCollection(i).filterBounds(GAZA_GEOM)
        n = c.size().getInfo()
        if n == 0:
            id_rows.append((i, "yes (no images over Gaza)", 0, "", "", ""))
            continue
        lo = ee.Date(c.aggregate_min("system:time_start")).format("YYYY-MM-dd").getInfo()
        hi = ee.Date(c.aggregate_max("system:time_start")).format("YYYY-MM-dd").getInfo()
        b = ",".join(c.first().bandNames().getInfo())
        id_rows.append((i, "yes", n, lo, hi, b))
    except Exception as e:
        id_rows.append((i, "NO", "", "", "", str(e)[:150]))
    print(id_rows[-1], flush=True)
idf = pd.DataFrame(id_rows, columns=["id", "exists", "images_over_gaza", "first", "last", "bands"])
for r in id_rows:
    add("id_check", r[0], f"exists={r[1]}; n={r[2]}; {r[3]}..{r[4]}; bands={r[5]}")

# ---- 2. Sentinel-2 ----
s2 = ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED").filterBounds(GAZA_GEOM).filterDate("2017-01-01", "2026-01-01")
s2df = times(s2)
add("s2", "tiles", len(s2df))
add("s2", "distinct_dates", s2df.date.nunique())
print("S2 tiles", len(s2df), "dates", s2df.date.nunique(), flush=True)

cs = ee.ImageCollection("GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED").filterBounds(GAZA_GEOM).select("cs_cdf")


def clear_frac(d):
    d = ee.Date(d)
    m = cs.filterDate(d, d.advance(1, "day")).mosaic()
    # unclear or uncovered pixels count as not clear
    f = m.gt(0.6).unmask(0).reduceRegion(ee.Reducer.mean(), GAZA_GEOM, 100, maxPixels=1e9)
    return ee.Feature(None, {"date": d.format("YYYY-MM-dd"), "f": f.get("cs_cdf")})


fr = []
for y, g in s2df.groupby("year"):
    ds = sorted(g.date.unique())
    res = ee.FeatureCollection(ee.List(ds).map(clear_frac)).getInfo()["features"]
    fr += [(x["properties"]["date"], x["properties"]["f"]) for x in res]
    print("S2 clear year", y, len(ds), flush=True)
frdf = pd.DataFrame(fr, columns=["date", "clear"])
frdf["year"] = frdf.date.str[:4].astype(int)
frdf["ok"] = frdf.clear >= 0.8
s2y = pd.DataFrame({
    "tiles": s2df.groupby("year").size(),
    "dates": s2df.groupby("year").date.nunique(),
    "dates_clear80": frdf.groupby("year").ok.sum(),
}).fillna(0).astype(int)
s2y.loc["total"] = s2y.sum()
for y, r in s2y.iterrows():
    add("s2_per_year", y, f"tiles={r.tiles}; dates={r.dates}; dates_clear>=80%={r.dates_clear80}")
frdf.to_csv(os.path.join(OUT, "s2_clear_fraction_by_date.csv"), index=False)

# ---- 3. Sentinel-1 ----
s1 = (ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(GAZA_GEOM).filterDate("2022-01-01", "2026-01-01")
      .filter(ee.Filter.eq("instrumentMode", "IW"))
      .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
      .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))
s1df = times(s1, "orbitProperties_pass", "relativeOrbitNumber_start")
s1g = s1df.groupby(["orbitProperties_pass", "relativeOrbitNumber_start"]).agg(
    scenes=("date", "size"), dates=("date", "nunique")).reset_index()
s1d = s1df.groupby("orbitProperties_pass").agg(scenes=("date", "size"), dates=("date", "nunique")).reset_index()
add("s1", "total_scenes", len(s1df))
add("s1", "total_distinct_dates", s1df.date.nunique())
for _, r in s1d.iterrows():
    add("s1_by_direction", r.orbitProperties_pass, f"scenes={r.scenes}; dates={r.dates}")
for _, r in s1g.iterrows():
    add("s1_by_orbit", f"{r.orbitProperties_pass} rel_orbit {r.relativeOrbitNumber_start}",
        f"scenes={r.scenes}; dates={r.dates}")

# ---- 4. Landsat ----
ls_tables = {}
first_l8 = None
for name, cid in [("L8", "LANDSAT/LC08/C02/T1_L2"), ("L9", "LANDSAT/LC09/C02/T1_L2")]:
    c = ee.ImageCollection(cid).filterBounds(GAZA_GEOM).filterDate("2013-01-01", "2026-01-01")
    df = times(c, "CLOUD_COVER")
    if name == "L8":
        first_l8 = df.date.min()
    df["lt20"] = df.CLOUD_COVER < 20
    t = df.groupby("year").agg(scenes=("date", "size"), dates=("date", "nunique"), scenes_cc_lt20=("lt20", "sum"))
    t["dates_cc_lt20"] = df[df.lt20].groupby("year").date.nunique()
    t = t.fillna(0).astype(int)
    t.loc["total"] = [len(df), df.date.nunique(), df.lt20.sum(), df[df.lt20].date.nunique()]
    ls_tables[name] = t
    for y, r in t.iterrows():
        add(f"landsat_{name}", y, f"scenes={r.scenes}; dates={r.dates}; scenes_cc<20={r.scenes_cc_lt20}; dates_cc<20={r.dates_cc_lt20}")
add("landsat", "first_L8_date_over_Gaza", first_l8)
pre = ls_tables["L8"]
print("first L8", first_l8, flush=True)

# ---- save ----
pd.DataFrame(rows, columns=["section", "item", "value"]).to_csv(os.path.join(OUT, "counts.csv"), index=False)
with open(os.path.join(OUT, "counts.md"), "w", encoding="utf-8") as f:
    f.write("# Gaza imagery counts (Gaza boundary = FAO GAUL, dates are UTC days)\n\n")
    f.write("## Dataset ID check\n\n" + idf.to_markdown(index=False) + "\n\n")
    f.write("## Sentinel-2 L2A, 2017-2025 (clear = Cloud Score+ cs_cdf > 0.6 over >= 80% of Gaza at 100 m; "
            "same-day tiles mosaicked; uncovered area counts as not clear)\n\n" + s2y.to_markdown() + "\n\n")
    f.write("## Sentinel-1 GRD IW VV+VH, 2022-2025\n\n"
            f"Total scenes {len(s1df)}, distinct dates {s1df.date.nunique()}\n\n"
            + s1d.to_markdown(index=False) + "\n\n" + s1g.to_markdown(index=False) + "\n\n")
    f.write(f"## Landsat 8 / 9 C2 L2, 2013-2025\n\nFirst Landsat 8 scene over Gaza: {first_l8}\n\n")
    for k, t in ls_tables.items():
        f.write(f"### {k}\n\n" + t.to_markdown() + "\n\n")
print("done")
