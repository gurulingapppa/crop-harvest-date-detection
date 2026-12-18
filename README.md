# Crop Harvest Date Detection

[![tests](https://github.com/gurulingapppa/crop-harvest-date-detection/actions/workflows/tests.yml/badge.svg)](https://github.com/gurulingapppa/crop-harvest-date-detection/actions/workflows/tests.yml)
![Python](https://img.shields.io/badge/python-3.11-blue)
![License](https://img.shields.io/badge/license-MIT-green)

This repo estimates **Rabi crop harvest dates for every pixel** from Sentinel-2 NDVI data cubes. It then summarises the dates per field and for the whole area.

It is a public-data rebuild of a harvest-monitoring method I used in production. The original walks the NDVI cube **backward in time** and calls a pixel harvested when its latest valid observations are consecutively bare. This rebuild keeps that rule exactly. It adds two things:

- **When:** a harvest date with an uncertainty bracket.
- **A crop gate,** so fallow land and orchards are not reported as "harvested".

![Harvest status and harvest date map](docs/images/harvest_date_map.png)

*Rabi 2024-25, a 10 × 10 km wheat belt near Sangrur, Punjab (1006 × 1009 pixels at 10 m). Left: status at the end of the season. Right: detected harvest date for harvested pixels. The town and an industrial block show up correctly as "no Rabi crop".*

---

## Results (Rabi 2024-25, Sangrur AOI)

| | |
|---|---|
| Sentinel-2 5-day composites (1 Nov 2024 – 15 May 2025) | 40 |
| Rabi crop area (passes the crop gate) | **7,638 ha** |
| Harvested by 15 May | **6,029 ha (79 % of crop)** |
| Not bare at the end (standing or residue) | 1,609 ha |
| No Rabi crop (town, roads, fallow, perennials) | 2,343 ha |
| Median harvest date | **9–10 April** (DOY 99.5); P10–P90 9–15 April |
| Median uncertainty bracket (last green → first bare) | 5 days |
| Harvest dates within the Rabi calendar (1 Mar – 30 Apr) | **98.9 %** |
| Field cells (250 m grid) with a date | 1,492 of 1,666 |

![Histogram of harvest dates](docs/images/harvest_date_histogram.png)

Punjab wheat is cut by combine harvesters within a few weeks, so a sharp peak in early-to-mid April is what the crop calendar predicts.

### How the rule sees a pixel

![Example pixel NDVI curves](docs/images/pixel_ndvi_curves.png)

The four panels show the following cases:

1. **Harvested.** NDVI plateaus at about 0.9 and then falls below 0.22 for good. The harvest lies between the last green and the first bare composite (shaded), and the reported date is the midpoint of that bracket.
2. **Truly standing.** A late or summer crop is still green at the end of the window.
3. **Failure case, shown deliberately.** The crop clearly dried down, but stubble and residue stay at NDVI 0.27–0.30, above the 0.22 threshold. The rule therefore says "not bare". Most of the 1,609 ha "not bare at the end" looks like this (see the validation below).
4. **No Rabi crop.** NDVI never reaches the crop gate.

The isolated dip around 26 Feb in panels 2–4 is residual haze or cloud shadow that the SCL mask missed. It comes from one bad composite, so the `min_consecutive = 2` requirement ignores it.

### Per-field summary

![Median harvest date per field cell](docs/images/field_harvest_map.png)

[`results/fields_summary.csv`](results/fields_summary.csv) has one row per field with these columns: area, cropped area, % of the crop harvested, and harvest-date median / P10 / P90. Without real boundaries, the fields are a 250 m grid. Pass `--fields your_fields.geojson` to use real polygons. All fields are rasterised once into a label image, so the summary is a single grouped pass however many fields there are.

---

## Method

```mermaid
flowchart LR
    A[AOI polygon] --> B[UTM 10 m grid]
    S2[Sentinel-2 L2A<br/>SCL cloud mask] --> C[NDVI, 5-day max composites<br/>1 Nov - 15 May]
    B --> C
    C --> G1{crop gate<br/>peak NDVI >= 0.5<br/>and bare at sowing}
    G1 -- no --> N[no Rabi crop]
    G1 -- yes --> W[backward walk from<br/>15 May to 1 Feb]
    W --> R{>= 2 consecutive<br/>valid obs. NDVI < 0.22?}
    R -- no --> S[not bare at end]
    R -- yes --> H[harvested<br/>date = midpoint of<br/>last green .. first bare]
    H --> F[per-field table]
    H --> M[maps, histogram]
    H --> V[checks: crop calendar<br/>+ Dynamic World]
```

### 1. NDVI cube

Sentinel-2 SR (harmonised) scenes are cloud-masked with the SCL band (cloud shadow, medium/high cloud, cirrus). They are reduced to **5-day max-NDVI composites** for 1 Nov – 15 May.

- **Why max:** haze and shadow only ever pull NDVI down, and the crop barely changes within 5 days.
- **Empty periods:** they stay NaN, just like the cloud value (50) in the original stored product.
- **Fetching:** every composite is fetched onto one fixed UTM grid with `ee.data.computePixels`, in parallel tiles, so all dates are pixel-identical.

### 2. Backward consecutive-drop rule (the original method)

```
walk observations latest -> oldest:
    cloud / no obs.     -> skip, look one step further back
    NDVI <  threshold   -> HIT  (bare soil)
    NDVI >= threshold   -> stop counting
harvested  <=>  consecutive HITs >= MIN_CONSECUTIVE
```

The parameters are the same as in production:

- **Threshold:** **0.22**. The original product stored NDVI as `100 + 100·NDVI`, with a threshold of 122 and a cloud value of 50.
- **`MIN_CONSECUTIVE`:** **2**.

Walking backward from the end of the season answers the question that matters operationally: *is this field bare now, and since when?* Requiring two consecutive valid observations makes a single cloud-shadow dip harmless. The rule is vectorised over the whole cube: one pass per time step, 0.14 s for the 1 M-pixel × 40-date cube here.

### 3. What this version adds

- **Harvest date.** The backward walk records where the bare run started (first bare) and the green observation that stopped it (last green). The true harvest lies in between. The reported date is the midpoint, and the bracket width is kept as an uncertainty measure; a cloudy spell widens it honestly.
- **Search window from 1 Feb.** The walk never reaches back into the sowing period, where a field is bare *before* the crop.
- **Crop gate.** The original ran only inside farm polygons, which were known to be cropped. On an open landscape, a pixel counts as a Rabi crop only if:
  - its season peak NDVI is ≥ 0.5, **and**
  - it dropped below 0.35 in Nov–Dec (sown on bare soil).

  The second condition removes sugarcane, orchards and tree rows. It reclassified 24 % of the pixels that were "standing" without it, and only 0.2 % of the harvested ones.

---

## Validation

There are no ground-truth harvest dates for this AOI, so the results were checked three ways.

**1. Crop calendar.** Rabi wheat and mustard in the north-western plains are harvested in March–April, with Punjab wheat concentrated in April. Of the harvested pixels, **98.9 % fall in 1 Mar – 30 Apr** and 98.7 % in April.

**2. Dynamic World (independent 10 m land cover, monthly mode label).**

| Check | Result |
|---|---|
| Harvested pixels that Dynamic World no longer calls *crops* in May | **92.9 %** |
| Pixels where Dynamic World's crop → non-crop month is within 1 month of ours | **99.4 %** |
| …in the same month | 1.1 % (Dynamic World flips one month **later** in 96 % of cases) |
| "Not bare at end" pixels that Dynamic World still calls *crops* in May | 22.0 % |

The agreement is strong, but there is a consistent **one-month lag**. Dynamic World labels a month by its most frequent label. A field cut on 10 April has spent part of April as a senescent crop, so its April mode is often still *crops*. The last row backs up the failure case shown above: most "not bare" pixels are not standing crops but residue above the threshold.

**3. Threshold sensitivity** (same cube, only the bare threshold changed):

| Threshold | Harvested ha | Not bare ha | Median date |
|---|---|---|---|
| 0.18 | 5,474 | 2,164 | 14–15 Apr |
| **0.22 (production)** | **6,029** | **1,609** | **9–10 Apr** |
| 0.26 | 6,326 | 1,310 | 9–10 Apr |
| 0.30 | 6,550 | 1,084 | 9–10 Apr |

The **harvest date is stable** across thresholds. The **harvested area is not**: it depends on how bright the residue is. For this landscape 0.26–0.30 would recover more of the residue-covered fields. The production value is kept here so the method stays faithful.

## Limitations

- **"Bare" ≠ "cut".** Fully senesced wheat standing in the field can drop below NDVI 0.22 a few days before the combine arrives. The detected date is best read as *the crop dried down or was cut by this date*. Separating the two needs SAR (Sentinel-1 VH changes sharply when the canopy structure is removed) or a soil index.
- **Residue and stubble** with NDVI above the threshold are missed, as shown above. Burning or ploughing afterwards makes them visible again.
- **Date resolution** is set by the composite length and clouds: about ±2.5 days in clear weather, more after cloudy spells (the bracket width is reported).
- **Square grid "fields".** Field cells that cut across real boundaries mix fields. Supply real polygons for per-field statistics.
- **One AOI and one season.** Validation is calendar- and land-cover-based, not ground truth.

---

## Quick start

```bash
pip install -r requirements.txt
export GEE_PROJECT="your-cloud-project-id"    # Earth Engine-enabled Google Cloud project

python run.py --aoi aois/sangrur_punjab.geojson --season 2025 --out outputs/sangrur_2025
# optional: --fields my_fields.geojson   --no-dw   --no-figures
```

`--season` is the harvest year (2025 means Rabi 2024-25). The first run downloads the NDVI cube and caches it in `outputs/.../cache/`. Re-runs, for example to tune thresholds in `harvestdate/config.py`, take seconds.

Outputs:

- `harvest_status.tif` (1 harvested, 2 not bare at end, 3 no Rabi crop)
- `harvest_doy.tif` (day of year)
- `fields_summary.csv`
- `summary.json`
- the four figures above

Tests need no Earth Engine access. They run the detector on synthetic wheat curves with known harvest dates, clouds, noise dips, fallow and perennial pixels:

```bash
pytest -q
```

## Repository layout

```
harvestdate/
  config.py     season calendar, rule thresholds, crop gate, data sources
  detect.py     backward consecutive-drop rule, crop gate, harvest date + bracket (pure NumPy)
  layers.py     Earth Engine: cloud-masked 5-day NDVI composites, Dynamic World labels
  grid.py       fixed UTM grid + tiled parallel computePixels fetcher
  fields.py     field rasterisation / grid fields, per-field and area summaries
  pipeline.py   end-to-end run, Dynamic World cross-check, threshold sensitivity
  figures.py    maps, histogram, field map, example pixel curves
run.py          CLI
tests/          synthetic-curve tests for the detector and field summaries
aois/           public AOI polygon
results/        summary.json and per-field table from the run above
docs/images/    result figures
```

## Tech stack

Python · Google Earth Engine (Sentinel-2 SR harmonised, Dynamic World) · NumPy · pandas · rasterio · GeoPandas · matplotlib · pytest · GitHub Actions

## License

MIT, see [LICENSE](LICENSE).
