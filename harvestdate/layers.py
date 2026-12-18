"""
layers.py
---------
Earth Engine image builders (nothing is downloaded here; see grid.fetch).
"""
import ee
import pandas as pd

from . import config


def init_ee():
    if not config.GEE_PROJECT:
        raise RuntimeError("Set the GEE_PROJECT environment variable to your Earth Engine-enabled "
                           "Google Cloud project ID (see README).")
    try:
        ee.Initialize(project=config.GEE_PROJECT)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=config.GEE_PROJECT)


def season_dates(season):
    """Composite start dates for a season named by its harvest year."""
    start = pd.Timestamp(f"{season - 1}-{config.SEASON_START_MMDD}")
    end = pd.Timestamp(f"{season}-{config.SEASON_END_MMDD}") + pd.Timedelta(days=1)
    starts = pd.date_range(start, end - pd.Timedelta(days=1), freq=f"{config.COMPOSITE_DAYS}D")
    return starts, end


def aoi_geometry(gdf):
    return ee.Geometry(gdf.to_crs("EPSG:4326").union_all().__geo_interface__)


def _mask_clouds(img):
    scl = img.select("SCL")
    keep = scl.remap(config.SCL_CLOUD_CLASSES, [0] * len(config.SCL_CLOUD_CLASSES), 1)
    return img.updateMask(keep)


def _ndvi(img):
    # normalizedDifference drops properties: keep the timestamp for filterDate
    return (img.normalizedDifference(["B8", "B4"]).toFloat().rename("NDVI")
            .copyProperties(img, ["system:time_start"]))


def ndvi_cube(region, season):
    """One band per COMPOSITE_DAYS period: max NDVI of clear observations.

    Max (not median) because residual haze and shadow only ever pull NDVI
    down; within 5 days the crop itself barely changes. Empty periods stay
    masked and come back as NaN, exactly like a cloud-flagged step in the
    original product."""
    starts, end = season_dates(season)
    s2 = (ee.ImageCollection(config.S2_COLLECTION).filterBounds(region)
          .filterDate(starts[0].strftime("%Y-%m-%d"), end.strftime("%Y-%m-%d"))
          .map(_mask_clouds).map(_ndvi))
    empty = ee.ImageCollection([ee.Image.constant(0).toFloat().rename("NDVI").updateMask(0)])
    bands = []
    for i, s in enumerate(starts):
        e = s + pd.Timedelta(days=config.COMPOSITE_DAYS)
        bands.append(s2.filterDate(s.strftime("%Y-%m-%d"), e.strftime("%Y-%m-%d"))
                     .merge(empty).max().rename(f"ndvi_{i:03d}"))
    # composite date = middle of its period
    mid = starts + pd.Timedelta(days=config.COMPOSITE_DAYS / 2)
    return ee.Image.cat(bands), mid


def dw_monthly_labels(region, season, months=(1, 2, 3, 4, 5)):
    """Dynamic World most-frequent label per calendar month of the harvest year."""
    bands = []
    for m in months:
        s = pd.Timestamp(year=season, month=m, day=1)
        e = s + pd.offsets.MonthBegin(1)
        bands.append(ee.ImageCollection(config.DW_COLLECTION).filterBounds(region)
                     .filterDate(s.strftime("%Y-%m-%d"), e.strftime("%Y-%m-%d"))
                     .select("label").mode().rename(f"dw_{m:02d}"))
    return ee.Image.cat(bands)


def true_colour(region, start, end):
    """Cloud-masked RGB median (reflectance 0-1) for figures."""
    return (ee.ImageCollection(config.S2_COLLECTION).filterBounds(region).filterDate(start, end)
            .map(_mask_clouds).select(["B4", "B3", "B2"]).median().divide(10000))
