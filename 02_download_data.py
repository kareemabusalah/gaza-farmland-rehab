"""Download reference/label datasets for the Gaza project into data/<source>/.

Run with the gaza env: python 02_download_data.py
Files are skipped if already present. Downloaded archives are only unzipped, never executed.
Not covered here (done separately): data/yin2025 (git clone of github.com/hyinhe/Gaza),
data/boundaries/gaza_governorates.gpkg and data/osm/* (see 02b_* steps / README).
"""
import zipfile
from pathlib import Path

import requests

DATA = Path(__file__).parent / "data"
H = {"User-Agent": "research-script/1.0"}
CKAN = "https://data.humdata.org/api/3/action/package_show"

# (HDX package id, subfolder, resource-name filter or None -> all resources, prefer formats)
HDX = [
    ("cod-ab-pse", "boundaries", "pse_admin_boundaries.shp.zip"),
    ("unosat-fao-gaza-strip-cropland-damage-assessment-june-2024", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-cropland-damage-assessment-july-2024", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-cropland-damage-assessment-august-2024", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-cropland-damage-analysis-september-2024", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-cropland-damage-assessment-december-2024", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-cropland-damage-assessment-july-2025", "unosat_cropland", None),
    ("unosat-fao-gaza-strip-greenhouse-comprehensive-damage-assessment-december-2024", "unosat_cropland", None),
    ("unosat-gaza-strip-comprehensive-damage-assessment-11-october-2025", "unosat_cda", None),
    ("damage-assessment-in-north-gaza-as-of-20-may-2021", "unosat_2021", None),
    ("geodata-of-damage-to-agricultural-areas-and-greenhouses-gaza-strip-occupied-p-september-23-2014", "unosat_2014", None),
    ("geodata-of-satellite-based-damage-assessment-of-gaza-strip-occupied-palestini-september-18-2014", "unosat_2014", None),
    ("gaza-strip-closed-and-access-restricted-areas", "ocha_access", None),
    ("state-of-palestine-humanitarian-access", "ocha_access", None),
]


def fetch(url, dest):
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest.name)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, headers=H, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    print("got ", dest, dest.stat().st_size // 1024, "KB")


def unzip(zpath):
    out = zpath.with_suffix("")
    if out.exists():
        return
    with zipfile.ZipFile(zpath) as z:
        for m in z.namelist():  # guard against path traversal
            if Path(m).is_absolute() or ".." in Path(m).parts:
                raise ValueError(f"unsafe path in {zpath}: {m}")
        z.extractall(out)


def osm():
    """Overpass query for Gaza bbox -> data/osm/roads.gpkg, water.gpkg (clipped to the 5 governorates)."""
    import json
    import geopandas as gpd
    from shapely.geometry import LineString, Point

    gov = gpd.read_file(DATA / "boundaries" / "gaza_governorates.gpkg").to_crs(4326)
    bbox = "31.2,34.2,31.62,34.6"  # S,W,N,E
    q = {
        "roads": f'[out:json][timeout:180];way["highway"]({bbox});out tags geom;',
        "water": f'[out:json][timeout:180];('
                 f'nwr["man_made"~"^(water_well|water_tower|water_works|water_tap|pumping_station|reservoir_covered|storage_tank|wastewater_plant)$"]({bbox});'
                 f'nwr["amenity"="drinking_water"]({bbox});nwr["natural"="spring"]({bbox});'
                 f'nwr["desalination"]({bbox});nwr["man_made"~"desalin"]({bbox});nwr["water_source"]({bbox});'
                 f'nwr["pump"]({bbox});nwr["waterway"="drain"]({bbox});'
                 f');out tags center geom;',
    }
    (DATA / "osm").mkdir(parents=True, exist_ok=True)
    for name, query in q.items():
        raw = DATA / "osm" / f"{name}_overpass_raw.json"
        if not raw.exists():
            r = requests.post("https://overpass-api.de/api/interpreter", data={"data": query}, headers=H, timeout=300)
            r.raise_for_status()
            raw.write_bytes(r.content)
        els = json.loads(raw.read_text(encoding="utf8"))["elements"]
        rows, geoms = [], []
        for e in els:
            tags = e.get("tags", {})
            if e["type"] == "way" and "geometry" in e and len(e["geometry"]) >= 2 and (name == "roads" or e["geometry"][0] != e["geometry"][-1] or tags.get("waterway")):
                g = LineString([(p["lon"], p["lat"]) for p in e["geometry"]])
            elif e["type"] == "node":
                g = Point(e["lon"], e["lat"])
            elif "center" in e:  # closed ways / relations (tanks, plants): use centre point
                g = Point(e["center"]["lon"], e["center"]["lat"])
            else:
                continue
            rows.append({"osm_type": e["type"], "osm_id": e["id"], **tags})
            geoms.append(g)
        gdf = gpd.GeoDataFrame(rows, geometry=geoms, crs=4326)
        gdf = gpd.clip(gdf, gov.union_all() if hasattr(gov, "union_all") else gov.unary_union)
        gdf = gdf.reset_index(drop=True)
        # gpkg field names are case-insensitive (OSM has both FIXME and fixme): keep first of each
        low = [c.lower() for c in gdf.columns]
        gdf = gdf.loc[:, [c for i, c in enumerate(gdf.columns) if low.index(low[i]) == i]]
        gdf.to_file(DATA / "osm" / f"{name}.gpkg", driver="GPKG")
        print(name, len(gdf), dict(gdf.geom_type.value_counts()))


import sys
if "osm" in sys.argv:
    osm()
    sys.exit()

_only = [a for a in sys.argv[1:] if a.startswith("only=")]  # e.g. only=unosat_2014 to run one subfolder
for pkg, sub, want in HDX:
    if _only and sub != _only[0][5:]:
        continue
    try:
        res = requests.get(CKAN, params={"id": pkg}, headers=H, timeout=60).json()["result"]["resources"]
        for r in res:
            if want and r["name"] != want:
                continue
            name = r["url"].split("/")[-1]
            if name in {"CE20140715PSE.shp.zip", "CE20140715PSE.SHP.zip", "CE20140715PSE.gdb.zip"}:
                # same bundle is attached to every 2014 package; keep a single copy
                dest = DATA / sub / name.lower()
            else:
                dest = DATA / sub / name
            try:
                fetch(r["url"], dest)
                if dest.suffix == ".zip":
                    unzip(dest)
            except Exception as e:
                print("FAILED", pkg, r["url"], e)
    except Exception as e:
        print("FAILED pkg", pkg, e)


# five Gaza governorates (adm1 PS02) from COD-AB admin2
import geopandas as gpd
_g = gpd.read_file(DATA / "boundaries/pse_admin_boundaries.shp/pse_admin2.shp")
_g = _g[_g.adm1_pcode == "PS02"][["adm2_name", "adm2_name1", "adm2_pcode", "adm1_name", "area_sqkm", "geometry"]].to_crs(4326)
assert len(_g) == 5
_g.to_file(DATA / "boundaries/gaza_governorates.gpkg", driver="GPKG")
print(_g[["adm2_name", "adm2_pcode", "area_sqkm"]])
