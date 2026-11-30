"""Blind labelling chips + contact sheets. Usage: python 14_label_chips.py"""
import math, time, csv, io
from pathlib import Path
import numpy as np, geopandas as gpd, rasterio, requests
from rasterio.windows import Window
from pyproj import Transformer
from PIL import Image, ImageDraw, ImageFont
from matplotlib import colormaps

R = Path(__file__).parent / "outputs"
OUT = R / "labels" / "chips"; TILES = OUT / "_tiles"; TILES.mkdir(parents=True, exist_ok=True)
H = {"User-Agent": "Mozilla/5.0 (academic chip viewer)"}
P = 256; GAP = 4; N = 10; HALF = 32
T = Transformer.from_crs(32636, 4326, always_xy=True)
sess = requests.Session(); sess.headers.update(H)
esri_ok = True

def tile(z, x, y):
    global esri_ok
    f = TILES / f"{z}_{x}_{y}.jpg"
    if not f.exists():
        for k in range(3):
            try:
                r = sess.get(f"https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}", timeout=30)
                r.raise_for_status(); f.write_bytes(r.content); time.sleep(0.05); break
            except Exception as e:
                time.sleep(2)
        else:
            return None
    return Image.open(f).convert("RGB")

def esri_chip(e, n):
    # ~200 m square, web-mercator axis aligned (ignores ~1 deg UTM/mercator rotation)
    lon, lat = T.transform(e, n); z = 18
    s = 256 * 2**z
    wx = (lon + 180) / 360 * s
    wy = (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * s
    half = 100 / (156543.034 / 2**z * math.cos(math.radians(lat))) / 1  # px
    x0, x1, y0, y1 = wx - half, wx + half, wy - half, wy + half
    tx0, tx1, ty0, ty1 = [int(v // 256) for v in (x0, x1, y0, y1)]
    mos = Image.new("RGB", ((tx1 - tx0 + 1) * 256, (ty1 - ty0 + 1) * 256))
    for tx in range(tx0, tx1 + 1):
        for ty in range(ty0, ty1 + 1):
            t = tile(z, tx, ty)
            if t is None: return None
            mos.paste(t, ((tx - tx0) * 256, (ty - ty0) * 256))
    box = (x0 - tx0 * 256, y0 - ty0 * 256, x1 - tx0 * 256, y1 - ty0 * 256)
    return mos.resize((P, P), Image.BILINEAR, box=box), half

def cross(img, h):
    # four ticks pointing at the centre, leaving gap of h+3 px so the pixel stays visible
    d = ImageDraw.Draw(img); c = P // 2
    for col, w in (((0, 0, 0), 3), ((255, 255, 0), 1)):
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            a, b = h + 4, h + 14
            d.line([c + dx * a, c + dy * a, c + dx * b, c + dy * b], fill=col, width=w)
    return img

def stretch(a, lo, hi):
    return np.clip((a - lo) / (hi - lo), 0, 1)

def up(arr):  # nearest-neighbour to 256
    return Image.fromarray((arr * 255).astype(np.uint8)).resize((P, P), Image.NEAREST)

def read(src, col, row):
    w = Window(col - HALF, row - HALF, 64, 64)
    a = src.read(window=w, boundless=True, fill_value=-32768).astype(float)
    a[a == -32768] = np.nan
    return a

def chips(pid, e, n, pre, post):
    col, row = [int(v) for v in ~pre.transform * (e, n)]
    a, b = read(pre, col, row), read(post, col, row)
    rgb = lambda s, i: up(np.nan_to_num(np.dstack([stretch(s[k], *i) for k in (2, 1, 0)]) if i[1] == 3000
                         else np.dstack([stretch(s[k], *i) for k in (3, 2, 1)])))
    cm = colormaps["RdYlGn"]
    nd = lambda s: Image.fromarray((cm(np.nan_to_num(stretch(s[6] / 1e4, 0, 0.8)))[..., :3] * 255).astype(np.uint8)).resize((P, P), Image.NEAREST)
    pan = [rgb(a, (300, 3000)), rgb(b, (300, 3000)), rgb(b, (500, 4500)), nd(a), nd(b)]
    pan = [cross(p, 2) for p in pan]
    if esri_ok:
        r = esri_chip(e, n)
        pan.append(cross(r[0], 6) if r else None)
    return pan

def row_img(pid, pan):
    ok = [p for p in pan if p is not None]
    img = Image.new("RGB", (len(ok) * P + (len(ok) - 1) * GAP, P + 18), "white")
    for i, p in enumerate(ok): img.paste(p, (i * (P + GAP), 18))
    ImageDraw.Draw(img).text((3, 2), pid, fill="black", font=FONT)
    return img

try: FONT = ImageFont.truetype("arial.ttf", 14)
except Exception: FONT = ImageFont.load_default()

def esri_dates():
    pts = gpd.read_file(R / "labels" / "candidates.gpkg").sort_values("point_id")
    g = pts.assign(y=pts.geometry.y).sort_values("y")
    sel = g.iloc[np.linspace(0, len(g) - 1, 10).astype(int)]
    rows = []
    for _, p in sel.iterrows():
        lon, lat = T.transform(p.geometry.x, p.geometry.y)
        try:
            r = sess.get("https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/identify",
                         params=dict(f="json", geometry=f"{lon},{lat}", geometryType="esriGeometryPoint", sr=4326, layers="visible:0",
                                     tolerance=1, mapExtent=f"{lon-.01},{lat-.01},{lon+.01},{lat+.01}", imageDisplay="400,400,96",
                                     returnGeometry="false"), timeout=30).json()["results"][0]["attributes"]
            rows.append((lat, lon, r.get("DATE (YYYYMMDD)", r.get("SRC_DATE2")), r.get("SOURCE_INFO"), r.get("DESCRIPTION"), r.get("RESOLUTION (M)"), r.get("BlockName")))
        except Exception as ex:
            rows.append((lat, lon, f"FAILED {ex}", "", "", "", ""))
    with open(OUT / "esri_dates.md", "w") as f:
        f.write("# Esri World Imagery capture dates\n\nIdentify on World_Imagery MapServer layer 0 (the 60cm/30cm layer drawn at zoom 18), 10 points spread south to north.\n\n"
                "| lat | lon | date (YYYYMMDD) | source | sensor | res (m) | block |\n|---|---|---|---|---|---|---|\n")
        for r in rows: f.write(f"| {r[0]:.4f} | {r[1]:.4f} | " + " | ".join(str(v) for v in r[2:]) + " |\n")
    print(*rows, sep="\n")

if __name__ == "__main__":
    esri_dates()
    pre = rasterio.open(R / "features" / "s2_pre.tif"); post = rasterio.open(R / "features" / "s2_post.tif")
    index = []; fails = 0
    for name, seed in (("area_sample", 1), ("candidates", 2)):
        g = gpd.read_file(R / "labels" / f"{name}.gpkg")
        order = np.random.default_rng(seed).permutation(len(g))
        g = g.iloc[order]
        for s in range(0, len(g), N):
            part = g.iloc[s:s + N]; rows = []
            for _, p in part.iterrows():
                pan = chips(p.point_id, p.geometry.x, p.geometry.y, pre, post)
                if pan[-1] is None and esri_ok and len(pan) == 6: fails += 1
                rows.append(row_img(str(p.point_id), pan))
            W = max(r.width for r in rows)
            sheet = Image.new("RGB", (W, sum(r.height for r in rows) + 6 * len(rows)), "white")
            y = 0
            for r in rows: sheet.paste(r, (0, y)); y += r.height + 6
            fn = f"{name}_{s // N + 1:03d}.png"; sheet.save(OUT / fn)
            index.append((fn, ";".join(map(str, part.point_id))))
            print(fn, flush=True)
    with open(OUT / "sheets_index.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["sheet", "point_ids"]); w.writerows(index)
    print("sheets", len(index), "esri fails", fails)
