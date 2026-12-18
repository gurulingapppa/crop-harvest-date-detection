"""
fields.py
---------
Per-field summaries. All fields are rasterised once onto the data grid as
an integer label image, then every statistic is a single grouped pass, so
thousands of fields cost about as much as one (the "vectorised" variant of
the original notebook, which replaced a slow clip-per-farm loop).
"""
import numpy as np
import pandas as pd
from rasterio import features

from . import config


def grid_fields(grid, size_m=config.FIELD_SIZE_M):
    """Square cells of `size_m` covering the grid, as a label image
    (1..n, 0 = none) plus their (row, col) cell index. Used when no real
    field boundaries are supplied."""
    step = max(1, int(round(size_m / grid.scale)))
    rows = np.arange(grid.height) // step
    cols = np.arange(grid.width) // step
    n_cols = cols.max() + 1
    labels = (rows[:, None] * n_cols + cols[None, :] + 1).astype(np.int32)
    return labels


def rasterize_fields(gdf, grid):
    """Field polygons -> label image (1..n in row order, 0 = outside any field)."""
    gdf = gdf.to_crs(grid.crs)
    shapes = ((geom, i + 1) for i, geom in enumerate(gdf.geometry) if geom is not None and not geom.is_empty)
    return features.rasterize(shapes, out_shape=grid.shape, transform=grid.transform,
                              fill=0, dtype=np.int32)


def summarise(labels, status, harvest_doy, pixel_area_m2, min_pixels=100):
    """One row per field: area, % harvested / standing / not cropped,
    harvest-date median and spread (day of year).

    Fields with fewer than `min_pixels` cropped pixels (1 ha at 10 m) get no date stats."""
    m = labels.ravel() > 0
    df = pd.DataFrame({"field": labels.ravel()[m], "status": status.ravel()[m],
                       "doy": harvest_doy.ravel()[m]})
    df = df[df.status != config.CLASS_NODATA]
    if df.empty:
        return pd.DataFrame()
    counts = pd.crosstab(df.field, df.status).reindex(
        columns=[config.CLASS_HARVESTED, config.CLASS_STANDING, config.CLASS_NOT_CROPPED], fill_value=0)
    counts.columns = ["harvested_px", "standing_px", "not_cropped_px"]
    out = counts.copy()
    total = counts.sum(axis=1)
    cropped = counts.harvested_px + counts.standing_px
    out["area_ha"] = (total * pixel_area_m2 / 10_000).round(2)
    out["cropped_ha"] = (cropped * pixel_area_m2 / 10_000).round(2)
    out["harvested_pct_of_crop"] = (100 * counts.harvested_px / cropped.where(cropped > 0)).round(1)

    h = df[df.status == config.CLASS_HARVESTED].groupby("field").doy
    stats = pd.DataFrame({"harvest_doy_median": h.median(), "harvest_doy_p10": h.quantile(0.1),
                          "harvest_doy_p90": h.quantile(0.9)})
    out = out.join(stats)
    enough = cropped >= min_pixels
    out.loc[~enough, ["harvested_pct_of_crop", "harvest_doy_median", "harvest_doy_p10", "harvest_doy_p90"]] = np.nan
    return out.reset_index().rename(columns={"field": "field_id"})


def area_summary(status, pixel_area_m2):
    """Hectares per status class over the whole AOI."""
    names = {config.CLASS_HARVESTED: "harvested", config.CLASS_STANDING: "standing",
             config.CLASS_NOT_CROPPED: "not_cropped"}
    return {name: round(float((status == c).sum()) * pixel_area_m2 / 10_000, 1) for c, name in names.items()}
