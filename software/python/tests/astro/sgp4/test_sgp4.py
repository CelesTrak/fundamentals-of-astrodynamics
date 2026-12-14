import numpy as np
import pytest

import src.valladopy.astro.sgp4.sgp4 as sgp4
from src.valladopy.astro.sgp4.utils import WGSModel

from ...conftest import DEFAULT_TOL, custom_isclose, custom_allclose


@pytest.fixture
def satrec_coeffs_nonds():
    """Coefficients for the satellite record when not using deep space."""
    return {
        "d2": -2.9337430867525674e-24,
        "d3": 8.72425270068883e-36,
        "d4": -3.0009425550003753e-47,
        "t3cof": 4.083102888579937e-24,
        "t4cof": 6.486675392955838e-36,
        "t5cof": 6.711692282239235e-48,
    }


@pytest.fixture
def satrec_state():
    return {
        "a": 4.165136398215488,
        "alta": 6.0295615102596924,
        "altp": 0.30071128617128307,
        "aycof": 0.0010552861263719983,
        "cc1": 1.9425158347208908e-13,
        "cc4": 1.2056623400361753e-09,
        "cc5": 2.0662701271427242e-07,
        "delmo": 6.3571512831144235,
        "eta": 0.9085028530232736,
        "argpdot": -7.437009265331242e-08,
        "omgcof": -3.510477365586775e-21,
        "sinmao": 0.3457191249346113,
        "t2cof": 2.9137737520813363e-13,
        "x1mth2": 0.8100072955438793,
        "x7thm1": 0.3299489311928454,
        "xlcof": 0.0019032757631354295,
        "xmcof": -2.4105286259805916e-15,
        "mdot": 0.008748086886633134,
        "nodedot": -1.2845672158012387e-06,
        "nodecf": -4.604617513547723e-19,
    }


def set_jd_startstop(sgp4_obj):
    start_ymdhms = (2024, 12, 12, 2, 3, 4)
    stop_ymdhms = (2024, 12, 14, 5, 6, 7)
    sgp4_obj.set_jd_from_from_ymdhms(start_ymdhms, stop_ymdhms)


def test_initl(epoch, oe_params):
    # Inputs
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.satrec.ecco, sgp4_obj.satrec.inclo, *_ = oe_params
    sgp4_obj.satrec.no_kozai = 0.00874808688806747

    # Expected outputs
    expected = {
        "ainv": 0.24008817584663986,
        "ao": 4.165136398215487,
        "con41": -0.43002188663163776,
        "con42": 0.05003647771939623,
        "cosio": 0.43588152571096744,
        "cosio2": 0.18999270445612076,
        "eccsq": 0.47295137105315993,
        "omeosq": 0.5270486289468401,
        "posq": 4.819032241803303,
        "rp": 1.3007112861712828,
        "rteosq": 0.7259811491676903,
        "sinio": 0.9000040530708066,
        "gsto": 0.574180126902192,
        "no_unkozai": 0.008748547019630244,
    }

    # Call method
    sgp4_obj.initl(epoch)

    # Check results
    for key in expected:
        assert custom_isclose(getattr(sgp4_obj.sgp4init_out, key), expected[key])


@pytest.mark.parametrize("satnum_str, satnum_exp", [("00005", 5), ("E8493", 148493)])
def test_decode_alpha5_satnum(satnum_str, satnum_exp):
    # Initialize SGP4 class
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Call method
    satnum = sgp4_obj.decode_alpha5_satnum(satnum_str)

    # Check results
    assert satnum == satnum_exp


@pytest.mark.parametrize(
    "satnum_str",
    [
        "I0001",  # disallowed character 'I'
        "O9999",  # disallowed character 'O'
        "#1234",  # invalid character
        "A12X3",  # conversion failure
        "",  # empty string
    ],
)
def test_decode_alpha5_satnum_bad(satnum_str):
    # Initialize SGP4 class
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Call method
    with pytest.raises(ValueError):
        sgp4_obj.decode_alpha5_satnum(satnum_str)


@pytest.mark.parametrize(
    "ephtype, accepted",
    [
        ("0", True),
        (" ", True),  # blank is treated as 0
        ("2", False),
        ("4", False),  # SGP4-XP element set
    ],
)
def test_twoline2rv_ephtype(ephtype, accepted):
    # Initialize SGP4 class
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Inputs: ephemeris type is column 63 of line 1 (from datalib/SGP4-VER.TLE)
    tle_line1 = "1 20413U 83020D   05363.79166667  .00000000  00000-0  00000+0 0  7041"
    tle_line1 = tle_line1[:62] + ephtype + tle_line1[63:]
    tle_line2 = "2 20413  12.3514 187.4253 7864447 196.3027 356.5478  0.24690082  7978"

    # Call method
    if accepted:
        sgp4_obj.twoline2rv(tle_line1, tle_line2)
        assert sgp4_obj.satrec.ephtype == 0
    else:
        with pytest.raises(ValueError, match="ephemeris type"):
            sgp4_obj.twoline2rv(tle_line1, tle_line2)


@pytest.mark.parametrize(
    "typerun, startmfe_exp, stopmfe_exp, deltamin_exp",
    [
        (sgp4.TypeRun.Catalog, -1440, 1440, 20),
        (sgp4.TypeRun.Verification, 0, 4320, 360),
        (sgp4.TypeRun.FromJD, 12863952.7377735, 12867015.7877738, 1),
    ],
)
def test_twoline2rv(typerun, startmfe_exp, stopmfe_exp, deltamin_exp):
    # TODO: Add more test cases

    # Initialize SGP4 class
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Inputs
    tle_line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
    tle_line2 = (
        "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667     0.00"
        "      4320.0        360.00"
    )

    # Expected sgp4_obj.satrec attributes
    expected = {
        "error": None,
        "satnum": 5,
        "satnum_str": "00005",
        "classification": sgp4.Classification.Unclassified,
        "intldesg": "58002B_",
        "epochyr": 0,
        "epochdays": 179.78495062,
        "ndot": 6.96919666594958e-13,
        "nddot": 0,
        "bstar": 2.8098e-05,
        "elnum": 475,
        "inclo": 0.5980929187319208,
        "nodeo": 6.08638547138321,
        "ecco": 0.1859667,
        "argpo": 5.790416027488515,
        "mo": 0.3373093125574321,
        "no_kozai": 0.04722944544077857,
        "revnum": 41366,
        "jdsatepoch": 2451722.5,
        "jdsatepochf": 0.7849506199999999,
    }

    # Set JD start and stop if typerun is `FromJD`
    if typerun == sgp4.TypeRun.FromJD:
        set_jd_startstop(sgp4_obj)

    # Call method
    startmfe, stopmfe, deltamin, r_init, v_init = sgp4_obj.twoline2rv(
        tle_line1, tle_line2, typerun
    )

    # Expected state vectors
    r_exp = [7022.465292664065, -1400.0829675535483, 0.03995155416985751]
    v_exp = [1.8938410145129438, 6.405893759209845, 4.5348072503547385]

    # Check results
    assert np.isclose(startmfe, startmfe_exp, rtol=DEFAULT_TOL)
    assert np.isclose(stopmfe, stopmfe_exp, rtol=DEFAULT_TOL)
    assert np.isclose(deltamin, deltamin_exp, rtol=DEFAULT_TOL)
    assert np.allclose(r_init, r_exp, rtol=DEFAULT_TOL)
    assert np.allclose(v_init, v_exp, rtol=DEFAULT_TOL)
    for key in expected:
        # Non-float comparisons
        if key in [
            "error",
            "satnum",
            "satnum_str",
            "elnum",
            "revnum",
            "classification",
            "intldesg",
        ]:
            assert getattr(sgp4_obj.satrec, key) == expected[key]
        # Float comparisons
        else:
            assert custom_isclose(getattr(sgp4_obj.satrec, key), expected[key])


def test_sgp4init(oe_params, satrec_state, monkeypatch, caplog):
    # Patch SGP4 propagation method
    monkeypatch.setattr(sgp4.SGP4, "propagate", lambda *args: (None, None))

    # Initialize SGP4 class
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Inputs
    ecc, incl, node, argp, _, m = oe_params
    epoch = 20630.332154440228

    # Update `satrec` attributes
    sgp4_obj.satrec.satnum = 8195
    sgp4_obj.satrec.jdsatepoch = 2453911
    sgp4_obj.satrec.jdsatepochf = 0.8321544402
    sgp4_obj.satrec.no_kozai = 0.00874808688806747
    sgp4_obj.satrec.ecco = ecc
    sgp4_obj.satrec.inclo = incl
    sgp4_obj.satrec.nodeo = node
    sgp4_obj.satrec.argpo = argp
    sgp4_obj.satrec.mo = m
    sgp4_obj.satrec.bstar = 0.00011873
    sgp4_obj.satrec.ndot = 2.99978465186525e-12
    sgp4_obj.satrec.elnum = 813
    sgp4_obj.satrec.revnum = 22565
    sgp4_obj.satrec.classification = sgp4.Classification.Unclassified
    sgp4_obj.satrec.intldesg = "75081A"

    # Call method
    sgp4_obj.sgp4init(epoch)

    # Expected values (OEs do not change)
    satrec_expected = {
        "ecco": ecc,
        "inclo": incl,
        "nodeo": node,
        "argpo": argp,
        "mo": m,
    }
    for key in satrec_state:
        satrec_expected[key] = satrec_state[key]

    # Check results for default case
    assert sgp4_obj.use_deep_space
    for key in satrec_expected:
        assert custom_isclose(getattr(sgp4_obj.satrec, key), satrec_expected[key])

    # Check results for bypassing both deep space and non-deep space initialization
    sgp4_obj.satrec.no_kozai = 1
    sgp4_obj.sgp4init(epoch)
    assert (
        caplog.messages[0]
        == "Neither deep space nor non-deep space coefficients were initialized."
    )


def test_initialize_non_deep_space(satrec_coeffs_nonds):
    # Initialize SGP4 class and sgp4init_out
    sgp4_obj = sgp4.SGP4()
    sgp4_obj.sgp4init_out = sgp4.SGP4InitOutput()

    # Update some fields
    sgp4_obj.satrec.cc1 = 1.8730784787793202e-12
    sgp4_obj.sgp4init_out.ao = 0.1734465142323644

    # Call method
    sgp4_obj._initialize_non_deep_space(
        tsi=-1.2052706021039807, sfour=1.003135712869044
    )

    # Check results
    for key in satrec_coeffs_nonds:
        assert custom_isclose(getattr(sgp4_obj.satrec, key), satrec_coeffs_nonds[key])


def test_adjust_perigee():
    # Initialize SGP4 class and sgp4init_out
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.sgp4init_out = sgp4.SGP4InitOutput()

    # Update periapsis radius
    sgp4_obj.sgp4init_out.rp = 0.054164814075659616

    # Call method
    sfour, qzms24 = sgp4_obj._adjust_perigee(
        ss=1.0122292801892716, qzms2t=1.880279159015271e-09
    )

    # Check results
    assert np.isclose(sfour, 1.003135712869044, rtol=DEFAULT_TOL)
    assert np.isclose(qzms24, 6.042618427427583e-08, rtol=DEFAULT_TOL)


@pytest.mark.parametrize(
    "use_deep_space, r_expected, v_expected",
    [
        (
            True,
            [15223.91713658215, -17852.95881712704, 25280.39558224235],
            [1.0790417322899726, 0.8751873723850033, 2.4856828127422608],
        ),
        (
            False,
            [15258.747732537906, -17842.40805557358, 25305.446671970716],
            [1.0779326175291304, 0.8749235951398697, 2.4824442104097635],
        ),
    ],
)
def test_propagate(
    satrec_state,
    ds,
    dscom_data,
    dsinit_data,
    satrec_coeffs_nonds,
    use_deep_space,
    r_expected,
    v_expected,
):
    # Initialize SGP4 class and sgp4init_out
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.sgp4init_out = sgp4.SGP4InitOutput()

    # Set SGP4 object to use deep space
    sgp4_obj.ds = ds
    sgp4_obj.ds.dscom_out = dscom_data
    sgp4_obj.ds.dsinit_out = dsinit_data
    sgp4_obj.use_deep_space = use_deep_space

    # Update satellite record fields
    sgp4_obj.satrec.ecco = ds.ep
    sgp4_obj.satrec.inclo = ds.inclp
    sgp4_obj.satrec.nodeo = ds.nodep
    sgp4_obj.satrec.argpo = ds.argpp
    sgp4_obj.satrec.no = ds.np_
    sgp4_obj.satrec.mo = ds.mp
    sgp4_obj.satrec.bstar = 0.00011873
    sgp4_obj.satrec.isimp = use_deep_space
    # fmt: off
    attributes_to_update = [
        "nodedot", "argpdot", "mdot", "nodecf", "delmo", "eta", "sinmao",
        "cc1", "cc4", "cc5", "t2cof", "aycof", "omgcof", "xlcof", "xmcof",
        "x1mth2", "x7thm1"
    ]
    # fmt: on
    for attr in attributes_to_update:
        setattr(sgp4_obj.satrec, attr, satrec_state[attr])

    # Update other fields
    ds.dsinit_out.argpm = 4.62101381496092
    ds.dsinit_out.nodem = 4.87056586607196
    ds.dsinit_out.mm = 1.40277548491659
    sgp4_obj.grav_const.xke = 0.0743669161331734
    sgp4_obj.sgp4init_out.gsto = 0.574180126924752
    sgp4_obj.sgp4init_out.con41 = -0.430021886631647

    # Add non-deep space fields to satellite record
    if not use_deep_space:
        for key in satrec_coeffs_nonds:
            setattr(sgp4_obj.satrec, key, satrec_coeffs_nonds[key])

    # Call method
    r, v = sgp4_obj.propagate(t=120)

    # Check results
    assert custom_allclose(r, r_expected)
    assert custom_allclose(v, v_expected)


# Expected positions are from the published verification output
# (software/matlab/SGP4/tmatverDec2015.out, AFSPC mode) for TLEs in
# datalib/SGP4-VER.TLE
@pytest.mark.parametrize(
    "tle_line1, tle_line2, t, r_expected",
    [
        # 12-hour resonant (Molniya), at epoch and two days out
        (
            "1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
            "2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656",
            0,
            [2349.89483350, -14785.93811562, 0.02119378],
        ),
        (
            "1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
            "2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656",
            2880,
            [3417.20931586, -16038.79510665, 1894.74934058],
        ),
        # 12-hour resonant with a negative BSTAR
        (
            "1 21897U 92011A   06176.02341244 -.00001273  00000-0 -13525-3 0  3044",
            "2 21897  62.1749 198.0096 7421690 253.0462  20.1561  2.01269994104880",
            2880,
            [-17246.31075678, -7890.72601508, 4315.39410307],
        ),
        # Non-resonant, low inclination (Lyddane branch of dpper)
        (
            "1 23599U 95029B   06171.76535463  .00085586  12891-6  12956-2 0  2905",
            "2 23599   6.9327   0.2849 5782022 274.4436  25.2425  4.47796565123555",
            720,
            [7141.24742526, 20538.97115158, 2501.18059966],
        ),
    ],
)
def test_propagate_deep_space(tle_line1, tle_line2, t, r_expected):
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.twoline2rv(tle_line1, tle_line2)

    r, _ = sgp4_obj.propagate(t)

    # Reference values are given to 1e-8 km
    assert np.allclose(r, r_expected, rtol=0, atol=1e-6)


def test_twoline2rv_negative_bstar_nddot():
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Negative nddot field (-30915-6), stored in rad/min^3
    sgp4_obj.twoline2rv(
        "1 16925U 86065D   06151.67415771  .02550794 -30915-6  18784-3 0  4486",
        "2 16925  62.0906 295.0239 5596327 245.1593  47.9690  4.88511875148616",
    )
    xpdotp = 1440 / (2 * np.pi)
    assert custom_isclose(sgp4_obj.satrec.nddot, -0.30915e-6 / (xpdotp * 1440**2))

    # Negative BSTAR field (-13525-3)
    sgp4_obj.twoline2rv(
        "1 21897U 92011A   06176.02341244 -.00001273  00000-0 -13525-3 0  3044",
        "2 21897  62.1749 198.0096 7421690 253.0462  20.1561  2.01269994104880",
    )
    assert custom_isclose(sgp4_obj.satrec.bstar, -0.13525e-3)


def test_twoline2rv_epoch_before_2000():
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)

    # Two-digit epoch years 57-99 are 1957-1999 (here 1980, day 275.98708465)
    sgp4_obj.twoline2rv(
        "1 88888U          80275.98708465  .00073094  13844-3  66816-4 0    87",
        "2 88888  72.8435 115.9689 0086731  52.6988 110.5714 16.05824518  1058",
    )
    jd = sgp4_obj.satrec.jdsatepoch + sgp4_obj.satrec.jdsatepochf
    assert np.isclose(jd, 2444514.48708465, rtol=0, atol=1e-6)


# Error cases from datalib/SGP4-VER.TLE, at the time each one first fails
@pytest.mark.parametrize(
    "tle_line1, tle_line2, t, error",
    [
        (
            "1 22312U 93002D   06094.46235912  .99999999  81888-5  49949-3 0  3953",
            "2 22312  62.1486  77.4698 0308723 267.9229  88.7392 15.95744531 98783",
            494.2028672,
            sgp4.PropagationError.INVALID_ELEMENTS,
        ),
        (
            "1 33334U 78066F   06174.85818871  .00000620  00000-0  10000-3 0  6809",
            "2 33334  68.4714 236.1303 5602877 123.7484 302.5767  0.00001000 67521",
            0,
            sgp4.PropagationError.ECCENTRICITY_OUT_OF_RANGE,
        ),
        (
            "1 33333U 05037B   05333.02012661  .25992681  00000-0  24476-3 0  1534",
            "2 33333  96.4736 157.9986 9950000 244.0492 110.6523  4.00004038 10708",
            25,
            sgp4.PropagationError.NEGATIVE_SEMILATUS_RECTUM,
        ),
    ],
)
def test_propagate_stops_at_first_error(tle_line1, tle_line2, t, error):
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.twoline2rv(tle_line1, tle_line2)

    r, v = sgp4_obj.propagate(t)

    # The first error is kept (not overwritten by a later check), and no state is
    # returned
    assert sgp4_obj.satrec.error == error
    assert np.all(np.isnan(r)) and np.all(np.isnan(v))


def test_propagate_decay():
    sgp4_obj = sgp4.SGP4(wgs_model=WGSModel.WGS_72)
    sgp4_obj.twoline2rv(
        "1 28872U 05037B   05333.02012661  .25992681  00000-0  24476-3 0  1534",
        "2 28872  96.4736 157.9986 0303955 244.0492 110.6523 16.46015938 10708",
    )

    r, v = sgp4_obj.propagate(55)

    # Decay is flagged (code 6), but r and v are still computed
    assert sgp4_obj.satrec.error == sgp4.PropagationError.ORBITAL_DECAY
    assert sgp4_obj.satrec.error.value == 6
    assert np.all(np.isfinite(r)) and np.all(np.isfinite(v))
