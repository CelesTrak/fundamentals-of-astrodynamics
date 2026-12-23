"""
Tests for the SWIG-wrapped Vallado AstroLib module.

The wrapper exposes a curated, Pythonic subset of AstroLib: scalar astrodynamics
helpers, state/element conversions, frame transforms, and a few constants.
Assertions use round-trips and physical invariants rather than brittle magic
numbers.
"""

import math

import pytest

import astrolib as a

R = [7000.0, 0.0, 0.0]
V = [0.0, 7.546049108166282, 1.0]


def _flat(mat):
    """Flatten a 2-D SWIG matrix/list into plain floats."""
    return [float(v) for row in mat for v in row]


def test_module_constants():
    assert a.mu == pytest.approx(398600.4415)
    assert a.re == pytest.approx(6378.1363)
    assert a.speedoflight == pytest.approx(2.99792458e8)


def test_gstime_and_lstime_are_consistent_at_greenwich():
    jdut1 = 2451545.0
    gst = a.gstime(jdut1)
    lst, gst_from_lstime = a.lstime(0.0, jdut1)
    assert gst == pytest.approx(gst_from_lstime, abs=1e-12)
    assert lst == pytest.approx(gst, abs=1e-12)


def test_newton_anomaly_helpers_round_trip():
    ecc = 0.1
    nu = 1.0
    e0, mean_anomaly = a.newtonnu(ecc, nu)
    mean2, nu2 = a.newtone(ecc, e0)
    assert mean2 == pytest.approx(mean_anomaly, abs=1e-12)
    assert nu2 == pytest.approx(nu, abs=1e-12)


def test_findc2c3_zero_stumpff_values():
    c2, c3 = a.findc2c3(0.0)
    assert c2 == pytest.approx(0.5)
    assert c3 == pytest.approx(1.0 / 6.0)


def test_rv2coe_and_coe2rv_round_trip():
    p, sma, ecc, incl, raan, argp, nu, _m, _e0, arglat, truelon, lonper = a.rv2coe(R, V)
    assert p > 0.0
    assert sma > 0.0
    assert 0.0 <= ecc < 1.0
    assert incl > 0.0

    r2, v2 = a.coe2rv(p, ecc, incl, raan, argp, nu, arglat, truelon, lonper)
    assert r2 == pytest.approx(R, abs=1e-8)
    assert v2 == pytest.approx(V, abs=1e-10)


def test_rv2eq_and_eq2rv_round_trip():
    sma, _n, af, ag, chi, psi, meanlon_m, _meanlon_nu, fr = a.rv2eq(R, V)
    assert sma > 0.0
    assert fr in (-1, 1)

    r2, v2 = a.eq2rv(sma, af, ag, chi, psi, meanlon_m, fr)
    assert r2 == pytest.approx(R, abs=1e-8)
    assert v2 == pytest.approx(V, abs=1e-10)


def test_kepler_zero_delta_returns_same_state():
    r2, v2 = a.kepler(R, V, 0.0)
    assert r2 == pytest.approx(R, abs=1e-8)
    assert v2 == pytest.approx(V, abs=1e-10)


def test_frame_wrappers_return_expected_shapes():
    rpqw, vpqw = a.rv2pqw(R, V)
    assert len(rpqw) == 3
    assert len(vpqw) == 3

    rsw = a.rv2rsw(R, V)
    ntw = a.rv2ntw(R, V)
    assert len(rsw) == 5
    assert len(ntw) == 5
    assert all(len(row) == 3 for row in rsw)
    assert all(len(row) == 3 for row in ntw)

    # The final three rows are the pre-sized 3x3 transform matrix.
    for row in rsw[2:]:
        assert math.sqrt(sum(float(x) * float(x) for x in row)) == pytest.approx(1.0)


def test_ecef2ll_equator_surface():
    latgc, latgd, lon, hellp = a.ecef2ll([a.re, 0.0, 0.0])
    assert latgc == pytest.approx(0.0, abs=1e-12)
    assert latgd == pytest.approx(0.0, abs=1e-12)
    assert lon == pytest.approx(0.0, abs=1e-12)
    assert hellp == pytest.approx(0.0, abs=1e-8)


def test_double3_inputs_reject_wrong_length_sequence():
    with pytest.raises(ValueError):
        a.rv2coe([1.0, 2.0], V)
