"""
config.py
---------
All tunables for Rabi harvest detection. No credentials live here: the
Earth Engine project comes from the GEE_PROJECT environment variable.
"""
import os

GEE_PROJECT = os.environ.get("GEE_PROJECT")
OUTPUT_DIR = os.environ.get("HARVEST_OUTPUT_DIR", "outputs")

# ---------------------------------------------------------------------------
# Season calendar. A season is named by its harvest year: season 2025 means
# sowing from 1 Nov 2024, harvest search until 15 May 2025.
# ---------------------------------------------------------------------------
SEASON_START_MMDD = "11-01"      # previous calendar year
SEASON_END_MMDD = "05-15"
# The backward walk only looks at observations inside this window, so a
# pixel that was already bare at sowing time can't be called "harvested".
SEARCH_START_MMDD = "02-01"

COMPOSITE_DAYS = 5               # Sentinel-2 revisit with two satellites

# ---------------------------------------------------------------------------
# Harvest rule (faithful to the original production notebook)
# ---------------------------------------------------------------------------
# The original ran on a stored NDVI product where stored = 100 + 100 * NDVI
# and cloud = 50. Its threshold 122 is NDVI 0.22 on the true scale used here.
HARVEST_NDVI_THRESHOLD = 0.22    # NDVI below this = bare / harvested
MIN_CONSECUTIVE = 2              # consecutive valid "bare" observations needed

# ---------------------------------------------------------------------------
# Crop gate (added for open landscapes; the original ran inside farm
# polygons only, so it didn't need one). A pixel must have carried a real
# crop in the season, otherwise fallow land would count as "harvested".
# ---------------------------------------------------------------------------
MIN_PEAK_NDVI = 0.50
# A Rabi crop is sown on bare soil: NDVI must dip below this at some point
# before SOWING_END. Sugarcane, orchards and tree rows never do, so they are
# not reported as "standing Rabi crop".
SOWING_END_MMDD = "12-31"        # previous calendar year
SOWING_MAX_NDVI = 0.35

# Output classes of the status map
CLASS_NODATA = 0
CLASS_HARVESTED = 1      # bare at the end, harvest bracketed between two dates
CLASS_STANDING = 2       # still green at the latest valid observation
CLASS_NOT_CROPPED = 3    # no Rabi crop: fallow, built-up, perennial, or bare all window

# ---------------------------------------------------------------------------
# Fields: square grid cells when no field boundaries are supplied
# ---------------------------------------------------------------------------
FIELD_SIZE_M = 250

# ---------------------------------------------------------------------------
# Data sources (all public, via Google Earth Engine)
# ---------------------------------------------------------------------------
S2_COLLECTION = "COPERNICUS/S2_SR_HARMONIZED"
DW_COLLECTION = "GOOGLE/DYNAMICWORLD/V1"
SCL_CLOUD_CLASSES = [3, 8, 9, 10]      # shadow, cloud medium/high, cirrus
SCALE_M = 10

# Earth Engine pixel fetching (computePixels caps one response at 48 MB)
EE_MAX_BYTES = 48 * 1024 * 1024
EE_BYTES_SAFETY = 0.6
FETCH_WORKERS = 8
NODATA = -9999.0
