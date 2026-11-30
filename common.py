"""Shared setup: Earth Engine init and the Gaza boundary. Import this from every script."""
import os

import ee

ee.Initialize(project=os.environ.get("EE_PROJECT", "final-project-gaza"))

GAZA = ee.FeatureCollection("FAO/GAUL/2015/level0").filter(
    ee.Filter.eq("ADM0_NAME", "Gaza Strip")
)
GAZA_GEOM = GAZA.geometry()
BBOX = ee.Geometry.Rectangle([34.21, 31.21, 34.57, 31.60])  # box used for the proposal counts

WAR_START = "2023-10-07"

if __name__ == "__main__":
    n = GAZA.size().getInfo()
    area = GAZA_GEOM.area(10).divide(1e6).getInfo()
    print(f"features: {n}, area: {area:.1f} km2")
    assert n == 1 and 340 < area < 390, "Gaza boundary looks wrong"
