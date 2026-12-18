"""
detect.py
---------
Harvest detection on an NDVI data cube (T, H, W). Pure NumPy, so it is
fully unit-tested and independent of where the cube came from.

The core rule is the backward consecutive-drop walk from the original
production notebook:

    Walk the observations BACKWARD, latest -> oldest. For each pixel:
      cloud / no data (NaN)   -> skip, look one step further back
      NDVI <  threshold       -> HIT (bare soil after harvest)
      NDVI >= threshold       -> not a hit -> stop counting
    harvested  <=>  consecutive HIT count >= min_consecutive

On top of that, this module also returns WHEN: the last green observation
and the first bare one bracket the harvest. And a crop gate keeps fallow
land, which is bare all season, from being reported as harvested.
"""
import numpy as np

from . import config


def harvest_backward_consecutive(cube, threshold=config.HARVEST_NDVI_THRESHOLD,
                                 min_consecutive=config.MIN_CONSECUTIVE):
    """The original rule, vectorised over all pixels.

    cube: (T, H, W) NDVI, NaN where cloudy / no data, time ascending.
    Returns dict of (H, W) arrays:
      harvested   bool, consecutive bare run at the end >= min_consecutive
      run         int, length of that trailing bare run (valid steps only)
      first_bare  int, time index of the OLDEST step in that run (-1 if none)
      last_green  int, time index of the step that stopped the run (-1 if the
                  run reached the start of the window without a green step)
    """
    cube = np.asarray(cube, dtype=np.float32)
    T, H, W = cube.shape
    run = np.zeros((H, W), dtype=np.int32)
    seen = np.zeros((H, W), dtype=bool)       # a valid observation has been met
    done = np.zeros((H, W), dtype=bool)       # counting stopped by a green step
    first_bare = np.full((H, W), -1, dtype=np.int32)
    last_green = np.full((H, W), -1, dtype=np.int32)

    for t in range(T - 1, -1, -1):
        band = cube[t]
        valid = np.isfinite(band)
        hit = valid & (band < threshold)
        seen |= valid
        active = seen & ~done
        counting = active & hit
        run[counting] += 1
        first_bare[counting] = t                # keeps moving back while the run continues
        stop = active & valid & ~hit
        last_green[stop] = t
        done |= stop

    return {"harvested": run >= min_consecutive, "run": run,
            "first_bare": first_bare, "last_green": last_green}


def peak_ndvi(cube):
    """Season maximum NDVI per pixel (NaN where never observed)."""
    cube = np.asarray(cube, dtype=np.float32)
    out = np.full(cube.shape[1:], np.nan, dtype=np.float32)
    has = np.isfinite(cube).any(axis=0)
    out[has] = np.nanmax(cube[:, has], axis=0)
    return out


def classify(season_cube, search_start_index, sowing_end_index=None,
             threshold=config.HARVEST_NDVI_THRESHOLD, min_consecutive=config.MIN_CONSECUTIVE,
             min_peak=config.MIN_PEAK_NDVI, sowing_max=config.SOWING_MAX_NDVI):
    """Full-season classification.

    season_cube: (T, H, W) NDVI over the whole season (sowing -> end).
    search_start_index: first time index of the harvest search window; the
      backward walk never looks earlier than this.
    sowing_end_index: if given, steps [0, sowing_end_index) are the sowing
      period and a crop must have been below `sowing_max` in it (bare soil).
    Returns dict with:
      status      uint8 (H, W): 0 no data, 1 harvested, 2 standing, 3 not cropped
      first_bare  int (H, W): time index of first bare observation (harvested only, else -1)
      last_green  int (H, W): time index of last green observation before it (else -1)
      peak        float (H, W): season peak NDVI
    """
    season_cube = np.asarray(season_cube, dtype=np.float32)
    window = season_cube[search_start_index:]
    res = harvest_backward_consecutive(window, threshold, min_consecutive)
    peak = peak_ndvi(season_cube)

    observed = np.isfinite(window).any(axis=0)
    cropped = observed & (peak >= min_peak)
    if sowing_end_index:
        sow = season_cube[:sowing_end_index]
        sown_on_bare = (np.where(np.isfinite(sow), sow, np.inf) < sowing_max).any(axis=0)
        cropped &= sown_on_bare
    # "Bracketed" = a green observation was found inside the window, so the
    # crop was still standing at some point and then went bare.
    bracketed = res["last_green"] >= 0

    status = np.zeros(window.shape[1:], dtype=np.uint8)
    status[observed] = config.CLASS_NOT_CROPPED
    status[cropped & ~res["harvested"]] = config.CLASS_STANDING
    status[cropped & res["harvested"] & bracketed] = config.CLASS_HARVESTED

    harvested = status == config.CLASS_HARVESTED
    first_bare = np.where(harvested, res["first_bare"] + search_start_index, -1)
    last_green = np.where(harvested, res["last_green"] + search_start_index, -1)
    return {"status": status, "first_bare": first_bare, "last_green": last_green, "peak": peak}


def index_to_doy(index_map, dates):
    """Map time indices to day-of-year (float, NaN where index == -1).

    dates: sequence of numpy datetime64 / pandas Timestamps, one per time step."""
    import pandas as pd

    doy = np.asarray(pd.DatetimeIndex(dates).day_of_year, dtype=np.float32)
    out = np.full(index_map.shape, np.nan, dtype=np.float32)
    ok = index_map >= 0
    out[ok] = doy[index_map[ok]]
    return out


def harvest_doy(first_bare, last_green, dates):
    """Best estimate of harvest day-of-year: midpoint between the last green
    and the first bare observation (the true date lies in that bracket).
    Also returns the bracket width in days as an uncertainty measure."""
    fb = index_to_doy(first_bare, dates)
    lg = index_to_doy(last_green, dates)
    return (fb + lg) / 2.0, fb - lg
