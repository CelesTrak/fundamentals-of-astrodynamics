"""Tests for the DTM-2012 SWIG Python bindings.

These exercise the hand-written dtm2012_density() helper that loads the real
DTM-2012 coefficient file and evaluates the model. Assertions favour physical
INVARIANTS (positivity, finiteness, monotonic decay with altitude, plausible
temperature band) over brittle magic-number comparisons, since the absolute
numbers depend on the exact coefficient set and the chosen space-weather inputs.
"""

import math

import pytest

import dtm

# ---------------------------------------------------------------------------
# Representative model inputs (moderate solar / geomagnetic activity).
# ---------------------------------------------------------------------------
DAY_OF_YEAR = 180.0  # mid-year
LAT_RAD = 0.0  # equator
LON_RAD = 0.0
HL_RAD = math.pi  # local solar time ~ noon (hour angle)
F107 = 150.0  # instantaneous solar flux
F107_BAR = 150.0  # 81-day mean solar flux
AKP1 = 10.0  # geomagnetic activity (am index)
AKP2 = 10.0

# Plausible thermospheric temperature band [K] for these inputs.
TEMP_MIN_K = 200.0
TEMP_MAX_K = 4000.0


def _density(coeff, unc, alt_km, **over):
    """Run the model at one altitude, returning the DtmResult."""
    return dtm.dtm2012_density(
        coeff,
        unc[0],
        unc[1],
        unc[2],
        over.get("doy", DAY_OF_YEAR),
        alt_km,
        over.get("lat", LAT_RAD),
        over.get("lon", LON_RAD),
        over.get("hl", HL_RAD),
        over.get("f", F107),
        over.get("fbar", F107_BAR),
        over.get("akp1", AKP1),
        over.get("akp2", AKP2),
    )


# ---------------------------------------------------------------------------
# Module-level / import sanity.
# ---------------------------------------------------------------------------
def test_module_exposes_entry_points():
    """The primary helper and the result struct are importable."""
    assert hasattr(dtm, "dtm2012_density")
    assert hasattr(dtm, "DtmResult")


def test_namespace_scalar_helpers():
    """Low-level DTM_12 scalar utilities are surfaced and behave sanely."""
    # day_of_year(day, month, year): 1 Jan -> day 1.
    assert dtm.day_of_year(1, 1, 2020) == 1
    # leap_day: 2020 is a leap year, 2019 is not.
    assert dtm.leap_day(2020) != dtm.leap_day(2019)
    # hms2hr(12, 0, 0) -> 12.0 hours.
    assert dtm.hms2hr(12, 0, 0.0) == pytest.approx(12.0, abs=1e-9)
    # linear_interpolation midpoint.
    assert dtm.linear_interpolation(0.0, 0.0, 2.0, 10.0, 1.0) == pytest.approx(5.0)


# ---------------------------------------------------------------------------
# Core physics invariants (require the real coefficient file).
# ---------------------------------------------------------------------------
def test_coeff_file_present(data_available, coeff_file):
    """The shipped DTM-2012 coefficient file is present and readable."""
    assert data_available, f"missing coefficient file: {coeff_file}"


def test_density_positive_and_finite(data_available, coeff_file, unc_files):
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    r = _density(coeff_file, unc_files, 400.0)
    assert math.isfinite(r.ro) and r.ro > 0.0
    # All species number densities should be finite and non-negative.
    for n in (r.d_h, r.d_he, r.d_o, r.d_n2, r.d_o2):
        assert math.isfinite(n) and n >= 0.0


def test_temperature_plausible_band(data_available, coeff_file, unc_files):
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    r = _density(coeff_file, unc_files, 400.0)
    for t in (r.tz, r.tinf):
        assert math.isfinite(t)
        assert TEMP_MIN_K < t < TEMP_MAX_K, f"temperature out of band: {t} K"
    # Temperature at altitude should not exceed the exospheric asymptote.
    assert r.tz <= r.tinf + 1.0


def test_density_decreases_with_altitude(data_available, coeff_file, unc_files):
    """Mass density must fall monotonically with increasing altitude."""
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    altitudes = [300.0, 600.0, 900.0]
    densities = [_density(coeff_file, unc_files, a).ro for a in altitudes]
    for d in densities:
        assert math.isfinite(d) and d > 0.0
    for lower, higher in zip(densities, densities[1:]):
        assert higher < lower, f"density did not decrease: {densities}"
    # Thermosphere density should span orders of magnitude over 300->900 km.
    assert densities[0] > densities[-1] * 10.0


def test_temperature_increases_toward_exospheric(data_available, coeff_file, unc_files):
    """Local temperature rises with altitude toward the exospheric value."""
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    t_low = _density(coeff_file, unc_files, 200.0).tz
    t_high = _density(coeff_file, unc_files, 800.0).tz
    assert t_high >= t_low


def test_higher_solar_flux_raises_density(data_available, coeff_file, unc_files):
    """Higher solar flux should not lower the density at a fixed altitude."""
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    quiet = _density(coeff_file, unc_files, 400.0, f=80.0, fbar=80.0).ro
    active = _density(coeff_file, unc_files, 400.0, f=220.0, fbar=220.0).ro
    assert active > quiet


# ---------------------------------------------------------------------------
# Error handling.
# ---------------------------------------------------------------------------
def test_missing_coeff_file_raises(unc_files):
    """A bad coefficient path fails gracefully with RuntimeError, not a crash."""
    with pytest.raises(RuntimeError):
        dtm.dtm2012_density(
            "/nonexistent/path/dtm_2012_NF.dat",
            unc_files[0],
            unc_files[1],
            unc_files[2],
            DAY_OF_YEAR,
            400.0,
            LAT_RAD,
            LON_RAD,
            HL_RAD,
            F107,
            F107_BAR,
            AKP1,
            AKP2,
        )


def test_missing_uncertainty_file_raises(data_available, coeff_file, unc_files):
    """A bad uncertainty-grid path also fails gracefully with RuntimeError."""
    if not data_available:
        pytest.skip("DTM-2012 coefficient file unavailable")
    with pytest.raises(RuntimeError):
        dtm.dtm2012_density(
            coeff_file,
            "/nonexistent/unc1.dat",
            unc_files[1],
            unc_files[2],
            DAY_OF_YEAR,
            400.0,
            LAT_RAD,
            LON_RAD,
            HL_RAD,
            F107,
            F107_BAR,
            AKP1,
            AKP2,
        )
