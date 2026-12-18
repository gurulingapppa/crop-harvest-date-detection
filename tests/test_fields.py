import numpy as np
from affine import Affine

from harvestdate import config, fields
from harvestdate.grid import Grid


def test_grid_fields_cell_size():
    g = Grid("EPSG:32643", Affine(10, 0, 0, 0, -10, 1000), width=100, height=50)
    labels = fields.grid_fields(g, size_m=250)                  # 25 x 25 px cells
    assert labels.shape == (50, 100)
    assert labels.min() == 1 and len(np.unique(labels)) == 2 * 4
    assert (labels[:25, :25] == labels[0, 0]).all()


def test_summarise_area_and_dates():
    labels = np.array([[1, 1, 2, 2]] * 10)                      # 2 fields x 20 px
    status = np.array([[1, 2, 1, 3]] * 10, dtype=np.uint8)
    doy = np.where(status == 1, 100.0, np.nan)
    t = fields.summarise(labels, status, doy, pixel_area_m2=100, min_pixels=5).set_index("field_id")
    assert t.loc[1, "area_ha"] == 0.2
    assert t.loc[1, "harvested_pct_of_crop"] == 50.0
    assert t.loc[2, "harvested_pct_of_crop"] == 100.0
    assert t.loc[1, "harvest_doy_median"] == 100.0
    assert t.loc[2, "cropped_ha"] == 0.1


def test_small_fields_get_no_dates():
    labels = np.ones((2, 2), dtype=int)
    status = np.full((2, 2), config.CLASS_HARVESTED, dtype=np.uint8)
    t = fields.summarise(labels, status, np.full((2, 2), 100.0), 100, min_pixels=10)
    assert np.isnan(t.harvest_doy_median.iloc[0])


def test_area_summary():
    s = fields.area_summary(np.array([1, 1, 2, 3, 0]), pixel_area_m2=10_000)
    assert s == {"harvested": 2.0, "standing": 1.0, "not_cropped": 1.0}
