"""
figures.py
----------
Result figures: status + harvest-date maps, date histogram, per-field map,
and example pixel NDVI curves with the detected harvest bracket.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch

from . import config

STATUS_COLOURS = ["#ffffff", "#c0392b", "#27ae60", "#d5c4a1"]
STATUS_NAMES = ["no data", "harvested", "not bare at end (standing / residue)", "no Rabi crop"]


def _doy_to_label(doy, season):
    return (pd.Timestamp(f"{season}-01-01") + pd.Timedelta(days=int(doy) - 1)).strftime("%d %b")


def _extent(g):
    return [0, g.width * g.scale / 1000, 0, g.height * g.scale / 1000]


def maps(out, res, doy, table, g, season, labels_shape=None):
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.4), constrained_layout=True)
    ext = _extent(g)
    cmap = ListedColormap(STATUS_COLOURS)
    ax[0].imshow(res["status"], cmap=cmap, norm=BoundaryNorm(np.arange(-0.5, 4.5), 4),
                 extent=ext, interpolation="nearest")
    ax[0].legend(handles=[Patch(color=c, label=n) for c, n in zip(STATUS_COLOURS[1:], STATUS_NAMES[1:])],
                 loc="lower left", fontsize=9, framealpha=0.9)
    ax[0].set_title("Harvest status at end of season")

    d = np.where(res["status"] == config.CLASS_HARVESTED, doy, np.nan)
    lo, hi = np.nanpercentile(d, 2), np.nanpercentile(d, 98)
    im = ax[1].imshow(d, cmap="viridis", vmin=lo, vmax=hi, extent=ext, interpolation="nearest")
    ax[1].set_facecolor("#eeeeee")
    cb = fig.colorbar(im, ax=ax[1], shrink=0.85)
    ticks = np.linspace(lo, hi, 6)
    cb.set_ticks(ticks)
    cb.set_ticklabels([f"{_doy_to_label(t, season)} (DOY {int(t)})" for t in ticks])
    ax[1].set_title("Harvest date (day of year), harvested pixels only")
    for a in ax:
        a.set_xlabel("km")
        a.set_ylabel("km")
    fig.savefig(out / "harvest_date_map.png", dpi=130)
    plt.close(fig)


def histogram(out, res, doy, summary, season):
    h = doy[res["status"] == config.CLASS_HARVESTED]
    if not h.size:
        return
    fig, ax = plt.subplots(figsize=(10, 4.2), constrained_layout=True)
    bins = np.arange(np.floor(h.min() / 5) * 5, h.max() + 6, 5)
    ax.hist(h, bins=bins, color="#c0392b", edgecolor="white")
    ax.axvspan(60, 120, color="#f1c40f", alpha=0.15, label="Rabi harvest calendar (1 Mar - 30 Apr)")
    med = summary["harvest_doy"]["median"]
    ax.axvline(med, color="k", ls="--", lw=1, label=f"median {_doy_to_label(med, season)}")
    ticks = [32, 46, 60, 74, 91, 105, 121, 135]
    ax.set_xticks(ticks, [_doy_to_label(t, season) for t in ticks])
    ax.set_xlim(bins[0] - 5, bins[-1] + 5)
    ax.set_ylabel("pixels (10 m)")
    ax.set_title(f"Harvest dates, {summary['season']}: {h.size:,} harvested pixels, "
                 f"{summary['pct_in_mar_apr']}% in March-April")
    ax.legend()
    fig.savefig(out / "harvest_date_histogram.png", dpi=130)
    plt.close(fig)


def field_map(out, table, g, season):
    """Per-field median harvest date (grid cells)."""
    from .fields import grid_fields

    labels = grid_fields(g)
    lookup = np.full(labels.max() + 1, np.nan)
    t = table.dropna(subset=["harvest_doy_median"])
    lookup[t.field_id.values] = t.harvest_doy_median.values
    img = lookup[labels]
    fig, ax = plt.subplots(figsize=(8.4, 6.4), constrained_layout=True)
    lo, hi = np.nanpercentile(img, 2), np.nanpercentile(img, 98)
    im = ax.imshow(img, cmap="viridis", vmin=lo, vmax=hi, extent=_extent(g), interpolation="nearest")
    ax.set_facecolor("#eeeeee")
    cb = fig.colorbar(im, ax=ax, shrink=0.85)
    ticks = np.linspace(lo, hi, 5)
    cb.set_ticks(ticks)
    cb.set_ticklabels([_doy_to_label(x, season) for x in ticks])
    ax.set_title(f"Median harvest date per {config.FIELD_SIZE_M} m field cell")
    ax.set_xlabel("km")
    ax.set_ylabel("km")
    fig.savefig(out / "field_harvest_map.png", dpi=130)
    plt.close(fig)


def _pick(mask, cube, rng, prefer=None):
    idx = np.argwhere(mask)
    if not len(idx):
        return None
    if prefer is not None:
        score = prefer[mask]
        idx = idx[np.argsort(score)[:200]]
    # most cloud-free candidate
    n_valid = np.isfinite(cube[:, idx[:, 0], idx[:, 1]]).sum(axis=0)
    return tuple(idx[np.argmax(n_valid)])


def pixel_curves(out, cube, dates, res, doy, summary, season):
    rng = np.random.default_rng(0)
    med = summary["harvest_doy"]["median"]
    harv = res["status"] == config.CLASS_HARVESTED
    last = np.full(cube.shape[1:], np.nan, dtype=np.float32)    # last clear NDVI
    for t in range(cube.shape[0]):
        ok = np.isfinite(cube[t])
        last[ok] = cube[t][ok]
    stand = res["status"] == config.CLASS_STANDING
    fallow = (res["status"] == config.CLASS_NOT_CROPPED) & (res["peak"] > 0.3) & (res["peak"] < 0.45)
    picks = [
        ("Harvested: dry-down bracketed between the last green and first bare composite",
         _pick(harv, cube, rng, np.abs(np.nan_to_num(doy, nan=999) - med))),
        ("Not bare at end, truly green: a late / summer crop",
         _pick(stand & (last > 0.55), cube, rng)),
        ("Not bare at end, failure case: crop dried down but residue stays above 0.22",
         _pick(stand & (last > 0.24) & (last < 0.32), cube, rng)),
        ("No Rabi crop: peak NDVI never reaches the crop gate (fallow / scrub)",
         _pick(fallow, cube, rng)),
    ]
    picks = [p for p in picks if p[1] is not None]
    fig, axes = plt.subplots(len(picks), 1, figsize=(10, 3.1 * len(picks)), sharex=True, constrained_layout=True)
    axes = np.atleast_1d(axes)
    s0 = pd.Timestamp(f"{season}-{config.SEARCH_START_MMDD}")
    for ax, (title, (r, c)) in zip(axes, picks):
        y = cube[:, r, c]
        ok = np.isfinite(y)
        ax.plot(dates[ok], y[ok], "-o", ms=3.5, color="#2c3e50", lw=1.2, label="5-day max NDVI (clear obs.)")
        ax.plot(dates[~ok], np.full((~ok).sum(), 0.02), "x", color="#95a5a6", ms=4, label="cloud / no obs. (skipped)")
        ax.axhline(config.HARVEST_NDVI_THRESHOLD, color="#c0392b", ls="--", lw=1,
                   label=f"bare threshold {config.HARVEST_NDVI_THRESHOLD}")
        ax.axhline(config.MIN_PEAK_NDVI, color="#27ae60", ls=":", lw=1, label=f"crop gate {config.MIN_PEAK_NDVI}")
        ax.axvspan(s0, dates[-1], color="#f1c40f", alpha=0.10, label="harvest search window")
        if res["status"][r, c] == config.CLASS_HARVESTED:
            lg, fb = dates[res["last_green"][r, c]], dates[res["first_bare"][r, c]]
            ax.axvspan(lg, fb, color="#c0392b", alpha=0.25, label="harvest bracket")
            hd = pd.Timestamp(f"{season}-01-01") + pd.Timedelta(days=float(doy[r, c]) - 1)
            ax.axvline(hd, color="#c0392b", lw=2, label=f"detected harvest {hd:%d %b}")
        ax.set_ylim(-0.02, 0.95)
        ax.set_ylabel("NDVI")
        ax.set_title(title, loc="left", fontsize=11)
        ax.legend(fontsize=7.5, loc="upper left", ncol=2)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    fig.savefig(out / "pixel_ndvi_curves.png", dpi=130)
    plt.close(fig)


def make_all(out, cube, dates, res, doy, table, summary, g, aoi, season):
    maps(out, res, doy, table, g, season)
    histogram(out, res, doy, summary, season)
    field_map(out, table, g, season)
    pixel_curves(out, cube, dates, res, doy, summary, season)
