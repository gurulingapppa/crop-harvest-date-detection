"""
grid.py
-------
One fixed UTM pixel grid per AOI, and a tiled, parallel Earth Engine
fetcher that writes every layer onto exactly that grid.

Why: when layers are exported independently, their pixel grids drift apart
(different origins/shapes), which silently corrupts pixel-by-pixel change
detection. Requesting every layer through `ee.data.computePixels` with the
SAME affine transform guarantees identical pixels for every layer and date.
"""
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import ee
import geopandas as gpd
import numpy as np
from affine import Affine
from rasterio.features import geometry_mask

from . import config


@dataclass(frozen=True)
class Grid:
    crs: str            # e.g. "EPSG:32643"
    transform: Affine   # north-up, square pixels
    width: int
    height: int

    @property
    def shape(self):
        return (self.height, self.width)

    @property
    def scale(self):
        return self.transform.a


def utm_epsg(lon, lat):
    zone = int((lon + 180) // 6) + 1
    return f"EPSG:{(32600 if lat >= 0 else 32700) + zone}"


def grid_for_aoi(gdf, scale=config.SCALE_M):
    """Smallest north-up UTM grid at `scale` metres covering the AOI."""
    gdf = gdf.to_crs("EPSG:4326")
    centroid = gdf.union_all().centroid
    crs = utm_epsg(centroid.x, centroid.y)
    minx, miny, maxx, maxy = gdf.to_crs(crs).total_bounds
    minx, maxy = math.floor(minx / scale) * scale, math.ceil(maxy / scale) * scale
    width = math.ceil((maxx - minx) / scale)
    height = math.ceil((maxy - miny) / scale)
    return Grid(crs, Affine(scale, 0, minx, 0, -scale, maxy), width, height)


def aoi_mask(gdf, grid):
    """True for pixels inside the AOI polygon(s)."""
    geoms = gdf.to_crs(grid.crs).geometry
    return geometry_mask(geoms, out_shape=grid.shape, transform=grid.transform, invert=True)


def _tile_side(n_bands, bytes_per_value=4):
    budget = config.EE_MAX_BYTES * config.EE_BYTES_SAFETY
    return max(64, min(2048, int(math.sqrt(budget / (n_bands * bytes_per_value)))))


def _fetch_tile(image, grid, col0, row0, w, h, retries=3):
    x0, y0 = grid.transform * (col0, row0)
    request = {
        "expression": image,
        "fileFormat": "NUMPY_NDARRAY",
        "grid": {
            "dimensions": {"width": w, "height": h},
            "affineTransform": {"scaleX": grid.scale, "shearX": 0, "translateX": x0,
                                "shearY": 0, "scaleY": -grid.scale, "translateY": y0},
            "crsCode": grid.crs,
        },
    }
    last = None
    for attempt in range(retries):
        try:
            return ee.data.computePixels(request)
        except Exception as e:  # transient network / quota errors
            last = e
    raise RuntimeError(f"Tile at ({col0},{row0}) failed after {retries} tries: {last}")


def fetch(image, grid, nodata=config.NODATA, workers=config.FETCH_WORKERS):
    """Download an ee.Image onto `grid` as a float32 (bands, H, W) array.

    Masked pixels (clouds, outside data) come back as NaN. The image is
    unmasked to `nodata` server-side so masked and genuine zero values stay
    distinguishable."""
    band_names = image.bandNames().getInfo()
    image = image.toFloat().unmask(nodata)
    side = _tile_side(len(band_names))
    jobs = [(c, r, min(side, grid.width - c), min(side, grid.height - r))
            for r in range(0, grid.height, side) for c in range(0, grid.width, side)]
    out = np.full((len(band_names), grid.height, grid.width), np.nan, dtype=np.float32)

    def run(job):
        c, r, w, h = job
        return job, _fetch_tile(image, grid, c, r, w, h)

    with ThreadPoolExecutor(max_workers=min(workers, len(jobs))) as pool:
        for (c, r, w, h), arr in pool.map(run, jobs):
            for b, name in enumerate(band_names):
                out[b, r:r + h, c:c + w] = arr[name]
    out[out == nodata] = np.nan
    return out, band_names


def read_raster_onto_grid(path, grid, resampling="nearest"):
    """Reproject a local single-band GeoTIFF (e.g. your own tree-cover map)
    onto `grid`."""
    import rasterio
    from rasterio.warp import Resampling, reproject

    out = np.full(grid.shape, np.nan, dtype=np.float32)
    with rasterio.open(path) as src:
        reproject(source=rasterio.band(src, 1), destination=out,
                  src_nodata=src.nodata, dst_transform=grid.transform, dst_crs=grid.crs,
                  dst_nodata=np.nan, resampling=getattr(Resampling, resampling))
    return out


def load_aoi(path):
    gdf = gpd.read_file(path)
    return gdf.set_crs("EPSG:4326") if gdf.crs is None else gdf
