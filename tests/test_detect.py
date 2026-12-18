import numpy as np
import pandas as pd

from harvestdate import config, detect

# 5-day composites from 1 Nov 2024 to mid-May 2025 (season 2025)
DATES = pd.date_range("2024-11-03", "2025-05-13", freq="5D")
T = len(DATES)
S0 = int(np.searchsorted(DATES, pd.Timestamp("2025-02-01")))
SOW = int(np.searchsorted(DATES, pd.Timestamp("2025-01-01")))


def crop_curve(harvest_date, peak=0.85, bare=0.12, sow_ndvi=0.15):
    """Wheat-like curve: bare at sowing, green-up, plateau, sharp drop at harvest."""
    t = (DATES - DATES[0]).days.values.astype(float)
    green = sow_ndvi + (peak - sow_ndvi) / (1 + np.exp(-(t - 50) / 8))
    y = green.copy()
    if harvest_date is not None:
        y[DATES >= pd.Timestamp(harvest_date)] = bare
    return y.astype(np.float32)


def cube_of(*curves):
    return np.stack(curves, axis=1)[:, :, None]          # (T, n, 1)


def test_detects_known_harvest_date():
    for hd in ["2025-03-20", "2025-04-08", "2025-04-25"]:
        res = detect.classify(cube_of(crop_curve(hd)), S0, SOW)
        assert res["status"][0, 0] == config.CLASS_HARVESTED
        doy, width = detect.harvest_doy(res["first_bare"], res["last_green"], DATES)
        true = pd.Timestamp(hd).day_of_year
        # the true date lies inside the bracket, so the midpoint is within one composite
        assert abs(doy[0, 0] - true) <= config.COMPOSITE_DAYS
        assert width[0, 0] == config.COMPOSITE_DAYS


def test_clouds_are_skipped_not_counted():
    y = crop_curve("2025-04-08")
    after = np.where(DATES >= pd.Timestamp("2025-04-08"))[0]
    y[after[1:4]] = np.nan                                 # cloudy right after harvest
    res = detect.classify(cube_of(y), S0, SOW)
    assert res["status"][0, 0] == config.CLASS_HARVESTED
    assert DATES[res["first_bare"][0, 0]] >= pd.Timestamp("2025-04-08")


def test_cloud_gap_widens_the_bracket():
    y = crop_curve("2025-04-08")
    before = np.where(DATES < pd.Timestamp("2025-04-08"))[0]
    y[before[-3:]] = np.nan                                # cloudy before harvest
    res = detect.classify(cube_of(y), S0, SOW)
    _, width = detect.harvest_doy(res["first_bare"], res["last_green"], DATES)
    assert width[0, 0] == 4 * config.COMPOSITE_DAYS


def test_single_bare_observation_is_not_a_harvest():
    y = crop_curve(None)
    y[-1] = 0.10                                           # one noisy low value at the end
    res = detect.classify(cube_of(y), S0, SOW)
    assert res["status"][0, 0] == config.CLASS_STANDING


def test_mid_season_dip_does_not_count():
    y = crop_curve(None)
    y[S0 + 5] = 0.08                                       # residual cloud shadow in March
    res = detect.classify(cube_of(y), S0, SOW)
    assert res["status"][0, 0] == config.CLASS_STANDING


def test_fallow_and_perennial_are_not_rabi_crops():
    fallow = np.full(T, 0.15, dtype=np.float32)
    weedy = np.full(T, 0.35, dtype=np.float32)
    perennial = np.full(T, 0.75, dtype=np.float32)        # sugarcane / orchard: never bare at sowing
    res = detect.classify(cube_of(fallow, weedy, perennial), S0, SOW)
    assert (res["status"][:, 0] == config.CLASS_NOT_CROPPED).all()


def test_all_cloud_pixel_is_nodata():
    res = detect.classify(cube_of(np.full(T, np.nan, dtype=np.float32)), S0, SOW)
    assert res["status"][0, 0] == config.CLASS_NODATA


def test_backward_rule_matches_original_semantics():
    # latest -> oldest: [bare, cloud, bare, green, bare] -> run 2, stopped by green
    c = np.array([0.10, 0.80, 0.10, np.nan, 0.10], dtype=np.float32)[:, None, None]
    r = detect.harvest_backward_consecutive(c, 0.22, 2)
    assert r["run"][0, 0] == 2 and r["harvested"][0, 0]
    assert r["first_bare"][0, 0] == 2 and r["last_green"][0, 0] == 1
    r3 = detect.harvest_backward_consecutive(c, 0.22, 3)
    assert not r3["harvested"][0, 0]


def test_leading_clouds_at_the_end_are_ignored():
    c = np.array([0.8, 0.10, 0.10, np.nan, np.nan], dtype=np.float32)[:, None, None]
    r = detect.harvest_backward_consecutive(c, 0.22, 2)
    assert r["harvested"][0, 0] and r["last_green"][0, 0] == 0
