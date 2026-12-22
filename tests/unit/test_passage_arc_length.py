"""`Passage.get_xr_slice` / `get_m` must follow the passage, whatever its length."""

import numpy as np
import pytest

from turbodesign.passage import Passage


def _straight(length: float) -> Passage:
    x = np.linspace(0.0, length, 11)
    return Passage(x, np.full_like(x, 1.0), x, np.full_like(x, 1.5))


@pytest.mark.parametrize("length", [0.1, 1.0, 2.0])
@pytest.mark.parametrize("t_span", [0.0, 0.5, 1.0])
def test_meridional_length_matches_the_passage(length, t_span):
    m = _straight(length).get_m(t_span, resolution=21)
    np.testing.assert_allclose(m, np.linspace(0.0, length, 21), atol=1e-12)


@pytest.mark.parametrize("length", [0.1, 1.0, 2.0])
@pytest.mark.parametrize("percent_shroud", [None, (0.25, 0.75)])
def test_slice_covers_the_requested_fraction(length, percent_shroud):
    xr = _straight(length).get_xr_slice(0.5, (0.25, 0.75), percent_shroud, resolution=5)
    np.testing.assert_allclose(xr[:, 0], np.linspace(0.25, 0.75, 5) * length, atol=1e-12)
    np.testing.assert_allclose(xr[:, 1], 1.25, atol=1e-12)


def test_curved_passage_ends_where_the_walls_end():
    """Axial-to-radial bend: the slice must start at the inlet and end at the outlet."""
    a = np.linspace(0.0, np.pi / 2, 41)
    xhub, rhub = 0.2 * np.sin(a), 0.5 - 0.2 * np.cos(a)
    xshroud, rshroud = 0.1 * np.sin(a), 0.5 - 0.1 * np.cos(a)
    passage = Passage(xhub, rhub, xshroud, rshroud)
    for t_span, xw, rw in ((0.0, xhub, rhub), (1.0, xshroud, rshroud)):
        xr = passage.get_xr_slice(t_span, (0.0, 1.0), resolution=101)
        np.testing.assert_allclose(xr[[0, -1]], [[xw[0], rw[0]], [xw[-1], rw[-1]]], atol=1e-12)
    assert passage.get_m(0.0, 101)[-1] == pytest.approx(0.2 * np.pi / 2, rel=1e-3)
