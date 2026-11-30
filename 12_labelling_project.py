"""Build labelling.qgz for hand labelling. Run with QGIS's Python:
   "C:\\Program Files\\QGIS 4.2.1\\bin\\python-qgis.bat" 12_labelling_project.py
"""
import os
from qgis.core import (
    QgsApplication, QgsProject, QgsCoordinateReferenceSystem, QgsRasterLayer, QgsVectorLayer,
    QgsMultiBandColorRenderer, QgsContrastEnhancement, QgsEditorWidgetSetup, QgsRendererCategory,
    QgsMarkerSymbol, QgsCategorizedSymbolRenderer,
)

B = os.path.dirname(os.path.abspath(__file__))
app = QgsApplication([], False)
app.initQgis()
p = QgsProject.instance()
p.setCrs(QgsCoordinateReferenceSystem("EPSG:32636"))


def add(layer, visible=True):
    assert layer.isValid(), layer.name()
    p.addMapLayer(layer)
    p.layerTreeRoot().findLayer(layer.id()).setItemVisibilityChecked(visible)
    print("added", layer.name(), flush=True)
    return layer


def rgb(path, name, r, g, b, visible):
    l = QgsRasterLayer(os.path.join(B, path), name)
    assert l.isValid(), path
    ren = QgsMultiBandColorRenderer(l.dataProvider(), r, g, b)
    for band, setter in ((r, ren.setRedContrastEnhancement), (g, ren.setGreenContrastEnhancement),
                         (b, ren.setBlueContrastEnhancement)):
        ce = QgsContrastEnhancement(l.dataProvider().dataType(band))
        ce.setContrastEnhancementAlgorithm(QgsContrastEnhancement.ContrastEnhancementAlgorithm.StretchToMinimumMaximum)
        # ponytail: fixed stretch (reflectance x10000), retune in Layer Properties if washed out
        lo, hi = (500, 4500) if band == 4 else (300, 3000)
        ce.setMinimumValue(lo)
        ce.setMaximumValue(hi)
        setter(ce)
    l.setRenderer(ren)
    return add(l, visible)


# bottom to top. Bands: B2, B3, B4, B8, B11, B12, NDVI, NDBI, BSI, n_clear
add(QgsRasterLayer(
    "type=xyz&url=https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/%7Bz%7D/%7By%7D/%7Bx%7D&zmax=19&zmin=0",
    "Esri World Imagery (DATE UNVERIFIED)", "wms"), False)
add(QgsRasterLayer(os.path.join(B, "outputs", "damage", "rasters", "index_autumn2025.tif"),
                   "Damage index autumn 2025 (band 1 = z x100)"), False)
rgb(os.path.join("outputs", "features", "s2_pre.tif"), "S2 Oct-Nov 2022 true colour", 3, 2, 1, False)
rgb(os.path.join("outputs", "features", "s2_post.tif"), "S2 Oct-Nov 2025 false colour (NIR)", 4, 3, 2, False)
rgb(os.path.join("outputs", "features", "s2_post.tif"), "S2 Oct-Nov 2025 true colour", 3, 2, 1, True)

CLASSES = [{"0 intact": "0"}, {"1 cleared / bare soil": "1"}, {"2 rubble / structures": "2"}, {"3 greenhouse": "3"}]
COLOURS = {"0": "#2ca02c", "1": "#e6a23c", "2": "#d62728", "3": "#17becf"}


def ring(colour, shape="circle"):
    return QgsMarkerSymbol.createSimple(
        {"name": shape, "color": "0,0,0,0", "outline_color": colour, "outline_width": "0.6", "size": "4"})


for f, name in (("candidates.gpkg", "Candidates (800)"), ("area_sample.gpkg", "Area sample (300) - label first")):
    v = add(QgsVectorLayer(os.path.join(B, "outputs", "labels", f), name, "ogr"))
    v.setEditorWidgetSetup(v.fields().indexOf("label"), QgsEditorWidgetSetup("ValueMap", {"map": CLASSES}))
    cats = [QgsRendererCategory(k, ring(c), k) for k, c in COLOURS.items()]
    cats.append(QgsRendererCategory("", ring("#ffff00", "cross"), "unlabelled"))  # "" = all other values
    v.setRenderer(QgsCategorizedSymbolRenderer("label", cats))
    print(name, v.featureCount(), flush=True)

out = os.path.join(B, "labelling.qgz")
assert p.write(out), "project not written"
print("wrote", out)
app.exitQgis()
