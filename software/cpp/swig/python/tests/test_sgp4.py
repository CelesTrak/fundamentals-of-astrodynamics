"""Tests for the SWIG-generated Vallado SGP4 bindings.

The regression values for catalogue object 00005 come from Vallado's published
SGP4 verification output (tcppver.out), propagated with the WGS-72 gravity
model in AFSPC ('a') operation mode.
"""

import math

import pytest

import vallado_sgp4 as sgp4

# Canonical TLE for NORAD 00005 (first entry of Vallado's SGP4-VER.TLE).
LINE1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
LINE2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"

# Published TEME state at tsince = 0.0 min (km, km/s).
EXP_R = (7022.46529266, -1400.08296755, 0.03995155)
EXP_V = (1.893841015, 6.405893759, 4.534807250)


def make_satrec():
    """Parse the 00005 TLE into a fully initialised elsetrec."""
    satrec = sgp4.elsetrec()
    # typerun='c' (catalogue) parses the lines and calls sgp4init internally.
    sgp4.twoline2rv(LINE1, LINE2, "c", "m", "a", sgp4.wgs72, satrec)
    return satrec


# --------------------------------------------------------------------------- #
# Module surface / enums
# --------------------------------------------------------------------------- #
def test_grav_constants_exposed():
    assert sgp4.wgs72 != sgp4.wgs84
    assert {sgp4.wgs72old, sgp4.wgs72, sgp4.wgs84} == {0, 1, 2}


def test_getgravconst_wgs72():
    tumin, mus, re, xke, j2, j3, j4, j3oj2 = sgp4.getgravconst(sgp4.wgs72)
    assert re == pytest.approx(6378.135, abs=1e-3)  # earth radius (km)
    assert mus == pytest.approx(398600.8, abs=1e-1)  # gravitational param
    assert tumin > 0.0
    assert j2 == pytest.approx(0.001082616, abs=1e-9)


# --------------------------------------------------------------------------- #
# Time helpers
# --------------------------------------------------------------------------- #
def test_jday_known_value():
    jd, jdfrac = sgp4.jday_SGP4(2000, 1, 1, 12, 0, 0.0)
    # J2000.0 epoch.
    assert jd + jdfrac == pytest.approx(2451545.0, abs=1e-6)


def test_jday_invjday_roundtrip():
    jd, jdfrac = sgp4.jday_SGP4(2023, 7, 14, 6, 30, 15.5)
    year, mon, day, hr, minute, sec = sgp4.invjday_SGP4(jd, jdfrac)
    assert (year, mon, day, hr, minute) == (2023, 7, 14, 6, 30)
    assert sec == pytest.approx(15.5, abs=1e-6)


def test_days2mdhms():
    # 2024 is a leap year; day-of-year 60.5 -> Feb 29, 12:00.
    mon, day, hr, minute, sec = sgp4.days2mdhms_SGP4(2024, 60.5)
    assert (mon, day, hr, minute) == (2, 29, 12, 0)
    assert sec == pytest.approx(0.0, abs=1e-6)


def test_gstime_range():
    g = sgp4.gstime_SGP4(2451545.0)
    assert 0.0 <= g < 2.0 * math.pi


# --------------------------------------------------------------------------- #
# Vector helpers (double[3] in/out typemaps)
# --------------------------------------------------------------------------- #
def test_mag():
    assert sgp4.mag_SGP4([3.0, 4.0, 0.0]) == pytest.approx(5.0)


def test_dot():
    assert sgp4.dot_SGP4([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]) == pytest.approx(32.0)


def test_cross():
    out = sgp4.cross_SGP4([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    assert list(out) == pytest.approx([0.0, 0.0, 1.0])


def test_angle_perpendicular():
    a = sgp4.angle_SGP4([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    assert a == pytest.approx(math.pi / 2.0, abs=1e-9)


def test_double3_input_validation():
    with pytest.raises(Exception):
        sgp4.mag_SGP4([1.0, 2.0])  # wrong length


# --------------------------------------------------------------------------- #
# TLE parsing + propagation
# --------------------------------------------------------------------------- #
def test_twoline2rv_parses_satnum():
    satrec = make_satrec()
    assert satrec.error == 0
    assert satrec.satnum == 5
    assert satrec.satnumStr == "00005"


def test_unsupported_ephemeris_type():
    satrec = sgp4.elsetrec()
    line = LINE1[:62] + "4" + LINE1[63:]
    sgp4.twoline2rv(line, LINE2, "c", "m", "a", sgp4.wgs72, satrec)
    assert satrec.error == 9


def test_sgp4_regression_t0():
    """Propagate 00005 to tsince=0 and compare to the published TEME state."""
    satrec = make_satrec()
    ok, r, v = sgp4.sgp4(satrec, 0.0)
    assert ok
    assert satrec.error == 0
    assert list(r) == pytest.approx(list(EXP_R), abs=1e-2)  # within 10 m
    assert list(v) == pytest.approx(list(EXP_V), abs=1e-5)


def test_sgp4_propagation_stable():
    """Propagation over a full period stays finite and physically sane."""
    satrec = make_satrec()
    for tsince in range(0, 721, 20):
        ok, r, v = sgp4.sgp4(satrec, float(tsince))
        assert ok
        assert satrec.error == 0
        radius = sgp4.mag_SGP4(r)
        # 00005 is eccentric (e~0.186, a~8634 km): radius spans perigee~7028
        # to apogee~10240 km. Use a band that brackets the full orbit.
        assert 6900.0 < radius < 10400.0
        assert all(math.isfinite(x) for x in r)
        assert all(math.isfinite(x) for x in v)


def test_rv2coe_recovers_eccentricity():
    """state -> classical elements: recovered eccentricity matches the TLE."""
    satrec = make_satrec()
    _, r, v = sgp4.sgp4(satrec, 0.0)
    _, mus, _, _, _, _, _, _ = sgp4.getgravconst(sgp4.wgs72)
    p, a, ecc, incl, omega, argp, nu, m, arglat, truelon, lonper = sgp4.rv2coe_SGP4(
        r, v, mus
    )
    # rv2coe yields *osculating* elements from the TEME state, which differ
    # slightly from the TLE's *mean* elements -- so use loose tolerances.
    assert ecc == pytest.approx(0.1859667, abs=5e-3)
    assert math.degrees(incl) == pytest.approx(34.2682, abs=0.1)
