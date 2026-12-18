"""
pipeline.py
-----------
AOI + season -> NDVI cube (Earth Engine) -> harvest status and date per
pixel -> per-field table, Dynamic World cross-check, figures.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

from . import config, detect, fields, grid as gridmod, layers


def fetch_cube(aoi_gdf, season, cache_dir):
    """Download (or load the cached) season NDVI cube on the AOI's UTM grid."""
    g = gridmod.grid_for_aoi(aoi_gdf)
    cache = Path(cache_dir) / f"ndvi_cube_{season}.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        return z["cube"], pd.DatetimeIndex(z["dates"].astype("datetime64[ns]")), g
    region = layers.aoi_geometry(aoi_gdf)
    image, dates = layers.ndvi_cube(region, season)
    cube, _ = gridmod.fetch(image, g)                # (T, H, W), NaN = cloud / no obs.
    cube[:, ~gridmod.aoi_mask(aoi_gdf, g)] = np.nan
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, cube=cube, dates=dates.values.astype("datetime64[D]"))
    return cube, dates, g


def fetch_dw(aoi_gdf, season, g, cache_dir):
    cache = Path(cache_dir) / f"dw_monthly_{season}.npy"
    if cache.exists():
        return np.load(cache)
    arr, _ = gridmod.fetch(layers.dw_monthly_labels(layers.aoi_geometry(aoi_gdf), season), g)
    arr = np.moveaxis(arr, 0, -1)                     # (H, W, 5) labels Jan..May
    np.save(cache, arr)
    return arr


def dw_crosscheck(status, doy, dw, season):
    """Compare detected harvests with Dynamic World's monthly labels.

    DW 'crop end' = first month (Feb-May) whose label is no longer crops (4).
    Returns a dict of agreement numbers."""
    months = np.array([1, 2, 3, 4, 5])
    crops = dw == 4
    valid = np.isfinite(dw).all(axis=-1)
    harv = (status == config.CLASS_HARVESTED) & valid
    stand = (status == config.CLASS_STANDING) & valid
    last = dw[..., -1]
    out = {
        "harvested_px_checked": int(harv.sum()),
        "harvested_dw_not_crop_in_may_pct": round(100 * float((last[harv] != 4).mean()), 1) if harv.any() else None,
        "standing_px_checked": int(stand.sum()),
        "standing_dw_crop_in_may_pct": round(100 * float((last[stand] == 4).mean()), 1) if stand.any() else None,
    }
    # month in which DW leaves crops (after having been crops)
    was_crop = np.maximum.accumulate(crops, axis=-1)
    left = was_crop & ~crops
    has_left = left.any(axis=-1)
    dw_month = np.where(has_left, months[left.argmax(axis=-1)], 0)
    month_of_doy = np.asarray(pd.date_range(f"{season}-01-01", f"{season}-12-31").month)
    our_month = month_of_doy[np.clip(np.nan_to_num(doy, nan=1).astype(int) - 1, 0, len(month_of_doy) - 1)]
    both = harv & has_left & np.isfinite(doy)
    if both.any():
        # DW labels a month by its most frequent label, so a field harvested
        # mid-April can flip in April or May: count within one month as agreement
        diff = dw_month[both] - our_month[both]
        out.update({"pixels_with_dw_transition": int(both.sum()),
                    "dw_same_month_pct": round(100 * float((diff == 0).mean()), 1),
                    "dw_within_1_month_pct": round(100 * float((np.abs(diff) <= 1).mean()), 1),
                    "dw_month_minus_ours_counts": {int(k): int(v) for k, v in
                                                   zip(*np.unique(diff, return_counts=True))}})
    return out


def write_tif(path, arr, g, dtype, nodata):
    with rasterio.open(path, "w", driver="GTiff", height=g.height, width=g.width, count=1,
                       dtype=dtype, crs=g.crs, transform=g.transform, nodata=nodata,
                       compress="deflate") as dst:
        dst.write(arr.astype(dtype), 1)


def run(aoi_path, season, out_dir, fields_path=None, with_dw=True, make_figures=True):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    aoi = gridmod.load_aoi(aoi_path)
    layers.init_ee()

    cube, dates, g = fetch_cube(aoi, season, out / "cache")
    search_start = pd.Timestamp(f"{season}-{config.SEARCH_START_MMDD}")
    s0 = int(np.searchsorted(dates.values, search_start.to_datetime64()))
    sow_end = pd.Timestamp(f"{season - 1}-{config.SOWING_END_MMDD}") + pd.Timedelta(days=1)
    s_sow = int(np.searchsorted(dates.values, sow_end.to_datetime64()))
    res = detect.classify(cube, s0, s_sow)
    doy, width = detect.harvest_doy(res["first_bare"], res["last_green"], dates)

    write_tif(out / "harvest_status.tif", res["status"], g, "uint8", 0)
    write_tif(out / "harvest_doy.tif", np.nan_to_num(doy, nan=0), g, "uint16", 0)

    labels = (fields.rasterize_fields(gridmod.load_aoi(fields_path), g) if fields_path
              else fields.grid_fields(g))
    labels = np.where(gridmod.aoi_mask(aoi, g), labels, 0)
    pix = g.scale ** 2
    table = fields.summarise(labels, res["status"], doy, pix)
    table.to_csv(out / "fields_summary.csv", index=False)

    h = doy[res["status"] == config.CLASS_HARVESTED]
    summary = {
        "season": f"Rabi {season - 1}-{str(season)[-2:]}",
        "aoi": Path(aoi_path).stem, "grid": [g.height, g.width], "crs": g.crs,
        "composites": len(dates), "search_window_start": str(search_start.date()),
        "rule": {"threshold_ndvi": config.HARVEST_NDVI_THRESHOLD,
                 "min_consecutive": config.MIN_CONSECUTIVE, "min_peak_ndvi": config.MIN_PEAK_NDVI,
                 "sowing_max_ndvi": config.SOWING_MAX_NDVI},
        "area_ha": fields.area_summary(res["status"], pix),
        "fields": int(len(table)),
        "harvest_doy": {"median": float(np.median(h)) if h.size else None,
                        "p10": float(np.percentile(h, 10)) if h.size else None,
                        "p90": float(np.percentile(h, 90)) if h.size else None,
                        "median_bracket_days": float(np.nanmedian(width[res["status"] == 1])) if h.size else None},
        # Rabi calendar check: wheat/mustard in the plains is cut March-April
        "pct_in_mar_apr": round(100 * float(((h >= 60) & (h <= 120)).mean()), 1) if h.size else None,
        "pct_in_april": round(100 * float(((h >= 91) & (h <= 120)).mean()), 1) if h.size else None,
    }
    # How much do the headline numbers depend on the bare-soil threshold?
    sens = []
    for thr in (0.18, 0.22, 0.26, 0.30):
        r = detect.classify(cube, s0, s_sow, threshold=thr)
        d, _ = detect.harvest_doy(r["first_bare"], r["last_green"], dates)
        hh = d[r["status"] == config.CLASS_HARVESTED]
        sens.append({"threshold": thr, **fields.area_summary(r["status"], pix),
                     "median_doy": float(np.median(hh)) if hh.size else None})
    summary["threshold_sensitivity"] = sens
    if with_dw:
        summary["dynamic_world"] = dw_crosscheck(res["status"], doy, fetch_dw(aoi, season, g, out / "cache"), season)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))

    if make_figures:
        from . import figures
        figures.make_all(out, cube, dates, res, doy, table, summary, g, aoi, season)
    return summary
