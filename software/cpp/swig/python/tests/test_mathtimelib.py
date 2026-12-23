"""
pytest suite for the SWIG-wrapped Vallado MathTimeLib module.

Covers vector ops, matrix ops, rotations, time conversions, polynomial
solvers, and input validation. Numerically-verified cases use known closed
-form results (e.g. J2000 = JD 2451545.0, |[3,4,0]| = 5).
"""

import math

import pytest

import mathtimelib as m


def _flat(mat):
    """Flatten a 2-D matrix (lists or SWIG sequences) into a 1-D list."""
    return [float(v) for row in mat for v in row]


# --------------------------------------------------------------------------
# Vector operations
# --------------------------------------------------------------------------
def test_mag_pythagorean():
    assert m.mag([3.0, 4.0, 0.0]) == pytest.approx(5.0)


def test_dot_product():
    assert m.dot([1, 2, 3], [4, 5, 6]) == pytest.approx(32.0)


def test_cross_product_unit_vectors():
    # x_hat cross y_hat = z_hat
    assert m.cross([1, 0, 0], [0, 1, 0]) == pytest.approx([0.0, 0.0, 1.0])


def test_norm_unit_length():
    n = m.norm([3.0, 4.0, 0.0])
    assert n == pytest.approx([0.6, 0.8, 0.0])
    assert m.mag(n) == pytest.approx(1.0)


def test_angle_perpendicular_is_half_pi():
    assert m.angle([1, 0, 0], [0, 1, 0]) == pytest.approx(math.pi / 2.0)


def test_addvec_linear_combination():
    # 1*[1,0,0] + 1*[0,1,0] = [1,1,0]
    assert m.addvec(1.0, [1, 0, 0], 1.0, [0, 1, 0]) == pytest.approx([1, 1, 0])


def test_addvec3_linear_combination():
    assert m.addvec3(1.0, [1, 0, 0], 1.0, [0, 1, 0], 1.0, [0, 0, 1]) == pytest.approx(
        [1, 1, 1]
    )


# --------------------------------------------------------------------------
# Rotations
# --------------------------------------------------------------------------
def test_rot3_quarter_turn():
    # rot3 by +pi/2 maps x_hat -> -y_hat (Vallado's passive/coordinate rot)
    out = m.rot3([1.0, 0.0, 0.0], math.pi / 2.0)
    assert out == pytest.approx([0.0, -1.0, 0.0], abs=1e-12)


def test_rot1mat_identity_at_zero():
    mat = m.rot1mat(0.0)
    # Compare flattened against 3x3 identity.
    flat = [v for row in mat for v in row]
    assert flat == pytest.approx([1, 0, 0, 0, 1, 0, 0, 0, 1], abs=1e-12)


def test_rot1mat_is_orthonormal():
    mat = m.rot1mat(0.7)
    # Each row should be a unit vector.
    for row in mat:
        assert m.mag(list(row)) == pytest.approx(1.0)


# --------------------------------------------------------------------------
# Matrix operations
# --------------------------------------------------------------------------
def test_matvecmult_identity():
    ident = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert m.matvecmult(ident, [2, 3, 4]) == pytest.approx([2.0, 3.0, 4.0])


def test_matmult_2x2():
    a = [[1, 2], [3, 4]]
    b = [[5, 6], [7, 8]]
    res = m.matmult(a, b, 2, 2, 2)
    assert _flat(res) == pytest.approx([19, 22, 43, 50])


def test_mattrans():
    res = m.mattrans([[1, 2, 3], [4, 5, 6]], 2, 3)
    assert _flat(res) == pytest.approx([1, 4, 2, 5, 3, 6])


def test_matinverse_diagonal():
    res = m.matinverse([[2, 0], [0, 4]], 2)
    assert _flat(res) == pytest.approx([0.5, 0.0, 0.0, 0.25])


def test_determinant_diagonal():
    assert m.determinant([[2, 0], [0, 3]], 2) == pytest.approx(6.0)


def test_matadd_and_matsub_roundtrip():
    a = [[1, 2], [3, 4]]
    b = [[1, 1], [1, 1]]
    summed = m.matadd(a, b, 2, 2)
    back = m.matsub(summed, b, 2, 2)
    assert _flat(back) == pytest.approx([1, 2, 3, 4])


def test_cholesky_lower_triangular():
    # A = L L^T ; for [[4,2],[2,3]] -> L = [[2,0],[1,sqrt(2)]]
    res = m.cholesky([[4, 2], [2, 3]], 2)
    assert _flat(res) == pytest.approx([2.0, 0.0, 1.0, math.sqrt(2.0)])


# --------------------------------------------------------------------------
# Time conversions
# --------------------------------------------------------------------------
def test_jday_j2000():
    jd, jdfrac = m.jday(2000, 1, 1, 12, 0, 0.0)
    assert jd + jdfrac == pytest.approx(2451545.0)


def test_jday_invjday_roundtrip():
    jd, jdfrac = m.jday(2000, 1, 1, 12, 0, 0.0)
    year, mon, day, hr, minute, sec = m.invjday(jd, jdfrac)
    assert (year, mon, day, hr, minute) == (2000, 1, 1, 12, 0)
    assert sec == pytest.approx(0.0, abs=1e-6)


def test_jdayall_j2000():
    assert m.jdayall(2000, 1, 1, 12, 0, 0.0, "y") == pytest.approx(2451545.0)


def test_days2mdhms():
    mon, day, hr, minute, sec = m.days2mdhms(2000, 1.5)
    assert (mon, day, hr, minute) == (1, 1, 12, 0)
    assert sec == pytest.approx(0.0, abs=1e-6)


def test_finddays_inverse_of_days2mdhms():
    assert m.finddays(2000, 1, 1, 12, 0, 0.0) == pytest.approx(1.5)


def test_convtime_returns_full_tuple():
    # 16 by-reference doubles are appended to the return tuple.
    res = m.convtime(2004, 5, 14, 16, 43, 0.0, 0, -0.4399619, 32)
    assert len(res) == 16
    assert all(isinstance(x, float) for x in res)


# --------------------------------------------------------------------------
# Polynomial / scalar helpers
# --------------------------------------------------------------------------
def test_quadratic_real_roots():
    # x^2 - 3x + 2 = 0 -> roots 1 and 2
    r1r, r1i, r2r, r2i = m.quadratic(1.0, -3.0, 2.0, "R")
    roots = sorted([r1r, r2r])
    assert roots == pytest.approx([1.0, 2.0])
    assert r1i == pytest.approx(0.0) and r2i == pytest.approx(0.0)


def test_cubic_real_roots():
    # (x-1)(x-2)(x-3) = x^3 - 6x^2 + 11x - 6
    res = m.cubic(1.0, -6.0, 11.0, -6.0, "R")
    real_parts = sorted([res[0], res[2], res[4]])
    assert real_parts == pytest.approx([1.0, 2.0, 3.0], abs=1e-9)


def test_round_and_sgn_and_cot():
    assert m.round(2.6) == pytest.approx(3.0)
    assert m.sgn(-3.0) == pytest.approx(-1.0)
    assert m.cot(math.pi / 4.0) == pytest.approx(1.0)


def test_factorial():
    assert m.factorial(5) == pytest.approx(120.0)


def test_module_constants():
    assert m.pi == pytest.approx(math.pi)
    assert m.twopi == pytest.approx(2.0 * math.pi)


# --------------------------------------------------------------------------
# Input validation
# --------------------------------------------------------------------------
def test_mag_rejects_wrong_length_sequence():
    with pytest.raises(ValueError):
        m.mag([1.0, 2.0])  # needs length 3


def test_cross_rejects_wrong_length_sequence():
    with pytest.raises(ValueError):
        m.cross([1, 2, 3], [1, 2])  # second arg too short


def test_dot_rejects_non_sequence():
    with pytest.raises((ValueError, TypeError)):
        m.dot(5, [1, 2, 3])


def test_invalid_matrix_dimensions():
    with pytest.raises(ValueError):
        m.matmult([[1, 2], [3]], [[5], [6]], 2, 2, 1)
    with pytest.raises(ValueError):
        m.determinant([], 0)
