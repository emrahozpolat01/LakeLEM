import matplotlib
matplotlib.use("Agg")       # no figure windows

import numpy as np
import pytest

import delta_junction as djc
import toolik as tc
from lakelem.erosion import fit_D, fit_K_D, sediment_volume
from lakelem.flow import area_d8, area_dinf
from lakelem.topography import curvature, gradient


# simple cases with known answers

def test_slope_and_curvature():
    y, x = np.mgrid[0:20, 0:20] * 5.0
    z = 0.1 * x + 0.01 * y**2
    assert gradient(z, 5)[5, 5] == pytest.approx(np.sqrt(0.1**2 + 0.5**2))
    assert curvature(z, 5)[5, 5] == pytest.approx(0.02)


def test_area_on_a_plane():
    # water flows straight to the first row
    row = np.arange(10)
    z = np.tile(10.0 + row[:, None], (1, 7))
    basin = np.ones(z.shape, bool)
    assert np.allclose(area_d8(z, basin)[:, 3], 10 - row)

    # with D-infinity the outside is at 0 m, so the last row drains outside
    assert np.allclose(area_dinf(z, basin)[1:-1, 3], 9 - row[1:-1])


def test_d8_flows_through_a_pit():
    # a valley along column 3 with a hole in it
    y, x = np.mgrid[0:10, 0:7]
    z = 1.0 + y + 3 * abs(x - 3)
    z[5, 3] = 0.5
    area = area_d8(z, np.ones(z.shape, bool))
    assert area[0, 3] > area[5, 3] > area[7, 3]


def test_sediment_volume():
    # if the depth is equal to the radius, the cap is half a sphere
    lake_a = np.pi * 2**2
    vol, _ = sediment_volume(lake_a, 200)
    assert vol == pytest.approx((lake_a * 2 + lake_a * 2 / 3 + 2 / 3 * np.pi * 2**3) / 3)


def test_fit_finds_known_parameters():
    rng = np.random.default_rng(1)
    sumAmsn = rng.uniform(1e3, 1e5, 8)
    sumC = -rng.uniform(1, 50, 8)
    Xcoeff = rng.uniform(10, 100, 8)
    err = rng.uniform(1, 5, 8)

    Es = 2 + Xcoeff * (1e-6 * sumAmsn - 0.01 * sumC)
    C, D, K = fit_K_D(sumAmsn, sumC, Es, err, Xcoeff).params
    assert C == pytest.approx(2)
    assert D == pytest.approx(0.01)
    assert K == pytest.approx(1e-6)

    Es = -Xcoeff * 0.01 * sumC
    assert fit_D(sumC, Es, err, Xcoeff).params[0] == pytest.approx(0.01)


# Tables 1 and 2 of the paper (geometric sediment volumes)

@pytest.mark.parametrize("site, radius, R2, D", [
    (tc, 5, 0.93, 0.0072), (tc, 10, 0.91, 0.0073),
    (djc, 10, 0.75, 0.0202), (djc, 20, 0.77, 0.0235)])
def test_paper_tables(site, radius, R2, D):
    j = radius // 5 - 1
    k = site.R2[:, j].argmax()
    assert site.R2[k, j] == pytest.approx(R2, abs=0.006)
    assert site.fits[k, j].params[1] == pytest.approx(D, abs=0.00011)


def test_D_is_higher_in_discontinuous_permafrost():
    assert 2.7 < djc.mdl.params[1] / tc.mdl.params[1] < 3.0
    assert 2.0 < djc.mdl_D.params[0] / tc.mdl_D.params[0] < 2.2


def test_K_is_not_different_from_zero():
    for site in (tc, djc):
        low, high = site.mdl.conf_int(alpha=0.1)[2]
        assert low < 0 < high


# results of the MATLAB version at 10 m

@pytest.mark.parametrize("site, D, D_only", [
    (tc, 0.007265, 0.008669), (djc, 0.020235, 0.017863)])
def test_same_as_matlab(site, D, D_only):
    assert site.mdl.params[1] == pytest.approx(D, rel=0.002)
    assert site.mdl_D.params[0] == pytest.approx(D_only, rel=0.002)
