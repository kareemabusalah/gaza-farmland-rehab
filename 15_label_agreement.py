"""Agreement between the two independent Claude passes on the area sample, and a merged label table.
Run: python 15_label_agreement.py
"""
import glob
import os

import pandas as pd
from sklearn.metrics import cohen_kappa_score

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "labels", "claude")


def read(name):
    df = pd.read_csv(os.path.join(D, name), dtype={"point_id": str}, keep_default_na=False)
    assert df.point_id.is_unique and df.label_claude.isin([0, 1, 2, 3]).all(), name
    return df.set_index("point_id")


a, b = read("area_A.csv"), read("area_B.csv")
assert len(a) == len(b) == 300 and set(a.index) == set(b.index)
b = b.loc[a.index]
agree = a.label_claude == b.label_claude
out = [f"Area sample, two independent passes: n={len(a)}",
       f"overall agreement {agree.mean():.3f}, Cohen kappa {cohen_kappa_score(a.label_claude, b.label_claude):.3f}",
       "", "confusion (rows = pass A, cols = pass B):",
       pd.crosstab(a.label_claude, b.label_claude).to_string(), ""]
both_sure = (a.confidence >= 2) & (b.confidence >= 2)
out.append(f"both confidence >= 2: n={both_sure.sum()}, agreement {agree[both_sure].mean():.3f}")
out.append(f"either confidence 1:  n={(~both_sure).sum()}, agreement {agree[~both_sure].mean():.3f}")

area = pd.DataFrame({"label_A": a.label_claude, "conf_A": a.confidence, "note_A": a.note,
                     "label_B": b.label_claude, "conf_B": b.confidence, "note_B": b.note, "agree": agree})
area.to_csv(os.path.join(D, "area_merged.csv"))

cand = pd.concat([read(os.path.basename(f)).assign(src=os.path.basename(f))
                  for f in sorted(glob.glob(os.path.join(D, "cand_?.csv")))])
assert len(cand) == 800 and cand.index.is_unique
cand.to_csv(os.path.join(D, "candidates_merged.csv"))
gh = cand[cand.note.str.contains("greenhouse", case=False)]
out += ["", "candidates mentioning 'greenhouse' in the note, label by labeller file:",
        pd.crosstab(gh.src, gh.label_claude).to_string()]

# student's independent labels (field `label` in area_sample.gpkg), if any, against each Claude pass and the map
import geopandas as gpd  # noqa: E402
import rasterio  # noqa: E402

LAB = os.path.dirname(D)
g = gpd.read_file(os.path.join(LAB, "area_sample.gpkg"))
s = g[g.label.notna()].set_index("point_id")
if len(s):
    stu = s.label.astype(int)
    with rasterio.open(os.path.join(LAB, "..", "classify", "condition.tif")) as src:
        mp = pd.Series([int(v[0]) for v in src.sample([(p.x, p.y) for p in s.geometry])], index=s.index)
    unsure = s.note.fillna("").str.contains("not sure|idk|could be|might", case=False)
    out += ["", f"Student labels: n={len(s)} ({s.index.min()} to {s.index.max()}), class counts {stu.value_counts().sort_index().to_dict()}",
            f"  Claude A on the same points {a.label_claude[s.index].value_counts().sort_index().to_dict()}, "
            f"map {mp.value_counts().sort_index().to_dict()}"]
    for name, other in [("Claude pass A", a.label_claude[s.index]), ("Claude pass B", b.label_claude[s.index]), ("map (condition.tif)", mp)]:
        ok = stu == other
        out += ["", f"student vs {name}: agreement {ok.mean():.3f}, kappa {cohen_kappa_score(stu, other):.3f}; "
                    f"without the {unsure.sum()} points noted unsure: {ok[~unsure].mean():.3f}",
                "rows = student, cols = " + name, pd.crosstab(stu, other).to_string()]
    cons = agree[s.index]
    out += ["", f"where Claude A = B (n={cons.sum()}): student agrees on {(stu == a.label_claude[s.index])[cons].mean():.3f}; "
                f"where A != B (n={(~cons).sum()}): student sides with A {(stu == a.label_claude[s.index])[~cons].sum()}, "
                f"with B {(stu == b.label_claude[s.index])[~cons].sum()}, with neither {((stu != a.label_claude[s.index]) & (stu != b.label_claude[s.index]))[~cons].sum()}"]
    fallow = s.note.fillna("").str.contains("fallow|farmland", case=False) & (stu == 1)
    out.append(f"student class-1 points noted fallow / farmland: {fallow.sum()} of {(stu == 1).sum()}")
    pd.DataFrame({"student": stu, "claude_A": a.label_claude[s.index], "claude_B": b.label_claude[s.index], "map": mp,
                  "note_student": s.note, "note_A": a.note[s.index]}).to_csv(os.path.join(D, "student_vs_claude.csv"))

text = "\n".join(out)
print(text)
with open(os.path.join(D, "agreement.txt"), "w") as f:
    f.write(text + "\n")
