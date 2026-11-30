"""Does adding pre-war spring (Mar-May 2023) features give a better condition map?
Compares two condition rasters against the student's labels and Claude's labels on the area sample.
Run: python -I 20_spring_compare.py <autumn_only condition.tif> <spring condition.tif>
Writes outputs\\classify\\spring_vs_autumn.txt"""
import os
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from sklearn.metrics import cohen_kappa_score

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "outputs", "labels")
maps = {"autumn-only": sys.argv[1], "with spring 2023": sys.argv[2]}
g = gpd.read_file(os.path.join(LAB, "area_sample.gpkg")).set_index("point_id")
cl = pd.read_csv(os.path.join(LAB, "claude", "area_merged.csv")).set_index("point_id").loc[g.index]
xy = [(p.x, p.y) for p in g.geometry]
fp = np.load(os.path.join(HERE, "outputs", "features", "cache", "fao_footprint.npz"))["fp"].astype(bool)
stu = g.label.dropna().astype(int)
refs = {f"student (n={len(stu)})": stu, "Claude consensus (n=%d)" % cl.agree.sum(): cl.label_A[cl.agree],
        "Claude pass A (n=300)": cl.label_A, "Claude pass B (n=300)": cl.label_B}
out, rows, pred = [], [], {}
for name, path in maps.items():
    with rasterio.open(path) as s:
        a = s.read(1)
        pred[name] = pd.Series([int(v[0]) for v in s.sample(xy)], index=g.index)
    row = {"map": name, **{f"ha class {k}": round((a[fp] == k).sum() / 100) for k in range(4)}}
    for rn, ref in refs.items():
        p = pred[name][ref.index]
        row[f"OA {rn}"] = round((p == ref).mean(), 3)
        row[f"kappa {rn}"] = round(cohen_kappa_score(ref, p), 3)
    p = pred[name][stu.index]
    row["student 1 -> map 2 (rubble over-call)"] = int(((stu == 1) & (p == 2)).sum())
    row["student 2 -> map 1"] = int(((stu == 2) & (p == 1)).sum())
    row["map class 2 on student points"] = int((p == 2).sum())
    row["student class 2"] = int((stu == 2).sum())
    rows.append(row)
out.append(pd.DataFrame(rows).set_index("map").T.to_string())
a, b = (pred[k] for k in maps)
ch = a != b
out.append(f"\nsample points whose class changes between the maps: {ch.sum()} of 300 ({ch[stu.index].sum()} of the student's {len(stu)})")
d = pd.DataFrame({"autumn": a, "spring": b, "student": g.label, "claude_A": cl.label_A})[ch]
out.append(d.to_string())
s = stu.index
better, worse = ((b[s] == stu) & (a[s] != stu)).sum(), ((a[s] == stu) & (b[s] != stu)).sum()
out.append(f"\nagainst the student's labels the spring map fixes {better} points and breaks {worse}")
text = "\n".join(out)
print(text)
open(os.path.join(HERE, "outputs", "classify", "spring_vs_autumn.txt"), "w", encoding="utf-8").write(text + "\n")
