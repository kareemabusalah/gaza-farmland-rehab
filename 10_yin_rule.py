"""Yin et al. (2025)-style damage rule on Sentinel-2: harmonic NDVI fitted on Sep 2022-Sep 2023 only, a pixel is
damaged in a window if observed NDVI is >= 30% below the predicted value on 3 consecutive clear dates in the window.
Writes outputs/damage/rasters/yin_<window>.tif (uint8: 1 damaged, 0 not, 255 not observed = < MIN_OBS clear dates)
and outputs/damage/compare_yin.md.  Run: python 10_yin_rule.py
"""
import importlib
import os

import numpy as np
import rasterio

from common import ee

m05 = importlib.import_module("05_compare_unosat")
base = m05.base
WINDOWS, MIN_OBS, RAS, OUT, H, W = m05.WINDOWS, m05.MIN_OBS, m05.RAS, m05.OUT, m05.H, m05.W
BASE_START, BASE_END = "2022-09-01", "2023-10-01"   # Yin: one season, Sep 2022 - 2023
DROP, RUN = 0.30, 3
MIN_PRED = 0.1  # ponytail: ratio is meaningless when the expected NDVI is ~0 (bare soil); such pixels cannot be flagged


def yin_image(win, span, region):
    col = base.s2_daily(region, BASE_START, BASE_END)
    coef = base.fit_ee(col, "none")
    post = base.s2_daily(region, *span)

    def flag(i):
        x = base.add_x(i, "none")
        pred = x.select(base.xnames("none")).multiply(coef).reduce(ee.Reducer.sum())
        low = x.select("ndvi").lte(pred.multiply(1 - DROP)).And(pred.gt(MIN_PRED))
        return low.rename("low").addBands(x.select("ndvi").mask().rename("valid")).copyProperties(i, ["system:time_start"])

    def step(img, st):
        st = ee.Image(st)
        v, low = img.select("valid"), img.select("low")
        run = st.select("run").where(v, low.unmask(0).multiply(st.select("run").add(1)))  # masked date: run unchanged
        return ee.Image.cat([run.rename("run"), st.select("max").max(run).rename("max"),
                             st.select("n").add(v).rename("n")])

    init = ee.Image.cat([ee.Image(0).rename("run"), ee.Image(0).rename("max"), ee.Image(0).rename("n")])
    s = ee.Image(post.map(flag).sort("system:time_start").iterate(step, init))
    dam = s.select("max").gte(RUN)
    return ee.Image(dam.where(s.select("n").lt(MIN_OBS), 255)).toUint8().rename("yin")


def download():
    boxes = m05.tile_boxes()
    for win, span in WINDOWS.items():
        m05.mosaic(f"yin_{win}", boxes, lambda reg, win=win, span=span: yin_image(win, span, reg),
                   "uint8", 1, ["yin_damaged"], 255)
        print(win, "done", flush=True)


def table(a):  # a = (both, only_yin, only_other, neither) in px
    b, y, o, n = a
    t = b + y + o + n
    return (f"|  | other damaged | other not |\n|---|---|---|\n| Yin damaged | {b*.01:,.0f} ha | {y*.01:,.0f} ha |\n"
            f"| Yin not | {o*.01:,.0f} ha | {n*.01:,.0f} ha |\n\nagreement {100*(b+n)/t:.1f}%, "
            f"Yin flags {100*b/(b+o):.1f}% of other-damaged, {100*b/(b+y):.1f}% of Yin-flagged also other-damaged\n")


def main():
    download()
    _, match = m05.match_layers()
    md = ["# Yin-style rule vs departure index and FAO-UNOSAT\n",
          f"Rule: harmonic NDVI (const, 2 harmonics, no trend; OLS) fitted on {BASE_START} to {BASE_END} (Sentinel-2 L2A, Cloud Score+ >= 0.6, "
          f"one mosaic per date); damaged if observed NDVI <= {1-DROP:.1f} x predicted on {RUN} consecutive clear dates inside the window "
          f"(predicted NDVI > {MIN_PRED}). Not observed = fewer than {MIN_OBS} clear dates. Footprint = FAO-UNOSAT cropland layer "
          f"(both classes) of the matched month, 10 m grid. Index = departure index z <= {m05.THR:.2f}. All areas in ha, pixels 0.01 ha.\n"]
    summ = []
    for _, m in match.iterrows():
        win = m.window
        with rasterio.open(os.path.join(RAS, f"yin_{win}.tif")) as s:
            y = s.read(1)
        with rasterio.open(os.path.join(RAS, f"index_{win}.tif")) as s:
            z, n, _d = s.read()
        lay = m05.read_layer(m.layer)
        fp = m05.rast(lay.geometry).astype(bool)
        dam = m05.rast(lay[lay.Class == "Damaged cropland"].geometry).astype(bool) & fp
        yo = fp & (y != 255)
        yd = y == 1
        io = fp & (z != -32768) & (n >= MIN_OBS)
        idx = z <= round(m05.THR * 100)
        both_obs = yo & io
        cnt = lambda p, q, mk: ((p & q & mk).sum(), (p & ~q & mk).sum(), (~p & q & mk).sum(), (~p & ~q & mk).sum())  # noqa: E731
        summ.append((win, 100 * (yd & yo).sum() / yo.sum(), 100 * (idx & io).sum() / io.sum(),
                     100 * (dam & yo).sum() / yo.sum(), 100 * (~yo & fp).sum() / fp.sum()))
        md.append(f"## {win} (FAO layer {m.layer_date}, {m.gap_days:+d} d from window end)\n")
        md.append(f"Footprint {fp.sum()*.01:,.0f} ha; Yin-observed {yo.sum()*.01:,.0f} ha; Yin flags **{summ[-1][1]:.1f}%** of observed footprint; "
                  f"index flags {summ[-1][2]:.1f}%; FAO-UNOSAT damaged {summ[-1][3]:.1f}%.\n")
        md.append(f"### vs index (pixels observed by both, {both_obs.sum()*.01:,.0f} ha)\n" + table(cnt(yd, idx, both_obs)))
        md.append("### vs FAO-UNOSAT damaged cropland (Yin-observed footprint)\n" + table(cnt(yd, dam, yo)))
    md.insert(2, "## Summary (% of footprint)\n\n| window | Yin rule | index | FAO-UNOSAT | footprint not observed by Yin |\n|---|---|---|---|---|\n"
              + "".join(f"| {w} | {a:.1f} | {b:.1f} | {c:.1f} | {d:.1f} |\n" for w, a, b, c, d in summ))
    open(os.path.join(OUT, "compare_yin.md"), "w").write("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
