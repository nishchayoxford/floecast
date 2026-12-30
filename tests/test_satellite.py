import numpy as np
import pytest
from pyproj import Transformer

from floecast.satellite import pixels, reduce_window


def test_nearest_ease_cell_discards_land_interpolated_and_spillover_values():
    axis = np.array([-12.5, 12.5, 37.5])
    yaxis = axis[::-1]
    inverse = Transformer.from_crs(6931, 4326, always_xy=True)
    lon, lat = inverse.transform([-12500, 12500, 37500, -12500, 12500, 1e6],
                                 [-12500, -12500, -12500, 12500, 12500, 1e6])
    sic = np.array([[40, 40, 40], [80, 0, 55], [96, 0, 70]], dtype=float)
    flags = np.array([[0, 0, 0], [32, 4, 0], [0, 1, 8]], dtype=np.int16)
    sample = pixels(axis, yaxis, sic, flags, lat, lon)
    assert sample[0] == pytest.approx(.96)
    assert np.isnan(sample[[1,2,3,5]]).all()
    assert sample[4] == 0


def test_partial_windows_keep_open_and_unknown_distinct():
    assert reduce_window([.97, .82]) == ('supported_ice', .82, 2)
    assert reduce_window([.82, float('nan')]) == ('missing', .82, 1)
    assert reduce_window([.0, float('nan')]) == ('probable_open', .0, 1)
