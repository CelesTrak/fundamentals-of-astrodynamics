"""Tests for the SWIG-wrapped Vallado MSIS_Vers (NRLMSISE-00) atmospheric model.

The wrapped model is Vallado's C++ port of NRLMSISE-00. We drive the standard
reference case and assert physical invariants (positivity, finiteness, the
expected ~400 km magnitude, decrease with altitude, plausible temperatures)
rather than bit-exact magic numbers, since the Vallado port differs slightly
from the canonical C reference and exact constants are not guaranteed stable.

Array convention reminder: the model uses 1-based (Fortran-style) arrays, so
the wrappers return lists where index 0 is 0.0 padding and:
    d[6] = total mass density (kg/m^3, SI, because msis00init sets imr=1)
    t[1] = exospheric temperature (K)
    t[2] = temperature at the requested altitude (K)
"""

import math

import pytest

import msis

# ---- Standard NRLMSISE-00 reference inputs ---------------------------------
DOY = 172  # day of year (iyd; year is ignored by the model)
SEC = 29000.0  # UT seconds
ALT = 400.0  # km
GLAT = 60.0  # geodetic latitude, deg
GLONG = -70.0  # geodetic longitude, deg
LST = 16.0  # local apparent solar time, hours
F107A = 150.0  # 81-day average F10.7
F107 = 150.0  # daily F10.7
AP7 = [4.0] * 7  # the 7 ap indices
MASS = 48  # 48 -> compute all species + total mass density


def run_gtd7(
    alt=ALT,
    doy=DOY,
    sec=SEC,
    glat=GLAT,
    glong=GLONG,
    lst=LST,
    f107a=F107A,
    f107=F107,
    ap=None,
    mass=MASS,
):
    """Run gtd7 on a *fresh* model record (the per-call canonical pattern)."""
    if ap is None:
        ap = AP7
    model = msis.make_model()
    return msis.gtd7_py(model, doy, sec, alt, glat, glong, lst, f107a, f107, ap, mass)


# ---------------------------------------------------------------------------
# 1. Model construction / initialisation
# ---------------------------------------------------------------------------
def test_make_model_initialises_si_units_and_switches():
    m = msis.make_model()
    # msis00init sets metsel.imr = 1 (SI output) and csw.isw = 0.
    assert m.metsel.imr == 1
    assert m.csw.isw == 0
    # Gravity constants get filled during a run; before, re should be sane once set.


# ---------------------------------------------------------------------------
# 2. Total mass density at 400 km is positive, finite and physically sane
# ---------------------------------------------------------------------------
def test_total_mass_density_positive_and_finite():
    d, t = run_gtd7()
    rho = d[6]
    assert math.isfinite(rho)
    assert rho > 0.0


def test_total_mass_density_magnitude_at_400km():
    d, t = run_gtd7()
    rho = d[6]  # kg/m^3
    # NRLMSISE-00 at 400 km, moderate activity: order 1e-12 .. 1e-11 kg/m^3.
    assert 1e-13 < rho < 1e-10, f"rho={rho!r} out of plausible 400 km band"


# ---------------------------------------------------------------------------
# 3. Density decreases with altitude (400 km > 800 km)
# ---------------------------------------------------------------------------
def test_density_decreases_with_altitude():
    d400, _ = run_gtd7(alt=400.0)
    d800, _ = run_gtd7(alt=800.0)
    assert d400[6] > d800[6] > 0.0


def test_density_monotonic_decreasing_profile():
    rhos = [run_gtd7(alt=a)[0][6] for a in (200.0, 400.0, 600.0, 800.0)]
    assert all(math.isfinite(r) and r > 0.0 for r in rhos)
    assert all(rhos[i] > rhos[i + 1] for i in range(len(rhos) - 1)), rhos


# ---------------------------------------------------------------------------
# 4. Individual number densities are positive and finite
# ---------------------------------------------------------------------------
def test_species_number_densities_positive():
    d, _ = run_gtd7()
    # d[1]=He, d[2]=O, d[3]=N2, d[4]=O2, d[5]=Ar, d[7]=H, d[8]=N number densities.
    for idx in (1, 2, 3, 4, 5, 7, 8):
        assert math.isfinite(d[idx]), f"d[{idx}] not finite"
        assert d[idx] > 0.0, f"d[{idx}]={d[idx]!r} not positive"


# ---------------------------------------------------------------------------
# 5. Temperatures are in a plausible band
# ---------------------------------------------------------------------------
def test_exospheric_temperature_plausible():
    _, t = run_gtd7()
    texo = t[1]
    assert math.isfinite(texo)
    assert 500.0 < texo < 1500.0, f"exospheric temp {texo} K implausible"


def test_temperature_at_altitude_plausible_and_below_exo():
    _, t = run_gtd7()
    texo, talt = t[1], t[2]
    assert math.isfinite(talt)
    # At 400 km the temperature is near (and just below) the exospheric value.
    assert 500.0 < talt <= texo + 1.0


# ---------------------------------------------------------------------------
# 6. Output list shapes (1-based padding present)
# ---------------------------------------------------------------------------
def test_output_shapes_and_padding():
    d, t = run_gtd7()
    assert len(d) == 10
    assert len(t) == 3
    assert d[0] == 0.0  # 1-based padding slot
    assert t[0] == 0.0


# ---------------------------------------------------------------------------
# 7. ap input round-trip: length-7 and length-8 (1-based) forms agree
# ---------------------------------------------------------------------------
def test_ap_length7_and_length8_equivalent():
    ap8 = [0.0] + AP7  # 1-based form with leading pad
    d7, t7 = run_gtd7(ap=AP7)
    d8, t8 = run_gtd7(ap=ap8)
    assert d7[6] == pytest.approx(d8[6], rel=1e-12)
    assert t7[1] == pytest.approx(t8[1], rel=1e-12)


def test_ap_invalid_length_raises():
    m = msis.make_model()
    with pytest.raises(ValueError):
        msis.gtd7_py(m, DOY, SEC, ALT, GLAT, GLONG, LST, F107A, F107, [4.0] * 5, MASS)


# ---------------------------------------------------------------------------
# 8. Switch-vector accessor round-trip (default switches all on after a run)
# ---------------------------------------------------------------------------
def test_switch_vectors_default_to_on_after_run():
    m = msis.make_model()
    msis.gtd7_py(m, DOY, SEC, ALT, GLAT, GLONG, LST, F107A, F107, AP7, MASS)
    sw = m.csw.sw_list()
    swc = m.csw.swc_list()
    assert len(sw) == 26 and len(swc) == 26
    # gtd7 auto-runs tselec() with all switches = 1 (canonical default).
    assert all(v == 1 for v in sw[1:25]), sw
    assert all(v == 1 for v in swc[1:25]), swc


# ---------------------------------------------------------------------------
# 9. Determinism: repeated identical calls give identical results
# ---------------------------------------------------------------------------
def test_repeated_calls_are_deterministic():
    first = run_gtd7()[0][6]
    for _ in range(3):
        assert run_gtd7()[0][6] == first


def test_reused_model_across_altitudes_is_stable():
    """Reusing one model record across altitudes must stay finite & monotonic."""
    m = msis.make_model()
    rhos = []
    for a in (200.0, 400.0, 600.0, 800.0):
        d, _ = msis.gtd7_py(m, DOY, SEC, a, GLAT, GLONG, LST, F107A, F107, AP7, MASS)
        rhos.append(d[6])
    assert all(math.isfinite(r) and r > 0.0 for r in rhos), rhos
    assert all(rhos[i] > rhos[i + 1] for i in range(len(rhos) - 1)), rhos


# ---------------------------------------------------------------------------
# 10. gtd7d (high-altitude effective mass density) and gts7 (thermosphere)
# ---------------------------------------------------------------------------
def test_gtd7d_effective_mass_density_positive():
    m = msis.make_model()
    d, t = msis.gtd7d_py(m, DOY, SEC, ALT, GLAT, GLONG, LST, F107A, F107, AP7, MASS)
    assert math.isfinite(d[6]) and d[6] > 0.0
    assert 500.0 < t[1] < 1500.0


def test_gts7_thermosphere_densities_positive():
    m = msis.make_model()
    d, t = msis.gts7_py(m, DOY, SEC, ALT, GLAT, GLONG, LST, F107A, F107, AP7, MASS)
    # gts7 is the thermospheric kernel; species densities and temps stay sane.
    assert math.isfinite(t[1]) and 500.0 < t[1] < 1500.0
    for idx in (1, 2, 3):
        assert math.isfinite(d[idx]) and d[idx] > 0.0


# ---------------------------------------------------------------------------
# 11. Latitude sensitivity: changing latitude changes the result (model is live)
# ---------------------------------------------------------------------------
def test_latitude_changes_density():
    d_lo, _ = run_gtd7(glat=0.0)
    d_hi, _ = run_gtd7(glat=80.0)
    assert d_lo[6] != d_hi[6]
    assert math.isfinite(d_lo[6]) and math.isfinite(d_hi[6])
