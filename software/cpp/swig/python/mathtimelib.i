/* ============================================================================
 * mathtimelib.i  --  SWIG interface for Vallado's MathTimeLib (C++).
 *
 * Wraps the free functions in `namespace MathTimeLib` (MathTimeLib.h):
 *   - vector math:  round, cot, acosh, asinh, dot, mag, cross, norm, angle,
 *                   addvec, addvec3
 *   - rotations:    rot1/rot2/rot3 (vector), rot1mat/rot2mat/rot3mat (matrix)
 *   - matrices:     matinverse, matvecmult, matmult, vecouter, matequal,
 *                   matscale, matadd, matsub, mattrans, ludecomp, lubksub,
 *                   determinant, cholesky
 *   - polynomials:  cubicspl, quadratic, cubic, cubicinterp, factorial, sgn,
 *                   Percentile
 *   - time:         jday, jdayall, days2mdhms, invjday, finddays, jd2sse,
 *                   getIntDayofweek, convtime
 *
 * Pythonic mapping via typemaps:
 *   - input  double[3]   <- any length-3 Python sequence
 *   - output double[3]   -> returned as a Python list
 *   - std::vector<double> / matrix (vector<vector<double>>) <-> Python lists
 *   - double& / int&     -> appended to the Python return tuple
 *
 * NOTE on namespace macros: MathTimeLib.h defines `pi`, `twopi`, `infinite`,
 * `undefined` as preprocessor #defines *inside* the namespace, so SWIG cannot
 * surface them as module attributes automatically. They are re-exposed below.
 * ==========================================================================*/

%module(docstring="Python bindings for Vallado's MathTimeLib (math + time).") mathtimelib

%{
#include <cstring>
#include "MathTimeLib.h"
#include <stdexcept>

static void check_shape(const std::vector<std::vector<double>>& a, int rows, int cols) {
  if (rows <= 0 || cols <= 0 || a.size() != static_cast<size_t>(rows))
    throw std::invalid_argument("invalid matrix dimensions");
  for (const auto& row : a)
    if (row.size() != static_cast<size_t>(cols))
      throw std::invalid_argument("invalid matrix dimensions");
}
%}

%include "typemaps.i"
%include "exception.i"
%include "std_string.i"
%include "std_vector.i"

/* std::vector <-> Python list for the types MathTimeLib uses. */
namespace std {
  %template(VectorDouble) vector<double>;
  %template(VectorInt)    vector<int>;
  %template(MatrixDouble) vector< vector<double> >;
}

/* -------------------------------------------------------------------------
 * double[3] as an INPUT vector: accept any length-3 Python sequence.
 * Default for every "double name[3]" argument.
 * ---------------------------------------------------------------------- */
%typemap(in) double [3] (double tmp[3]) {
  if (!PySequence_Check($input) || PySequence_Length($input) != 3) {
    SWIG_exception_fail(SWIG_ValueError, "expected a sequence of length 3");
  }
  for (Py_ssize_t i = 0; i < 3; ++i) {
    PyObject *o = PySequence_GetItem($input, i);
    if (!o) SWIG_fail;
    tmp[i] = PyFloat_AsDouble(o);
    Py_XDECREF(o);
    if (PyErr_Occurred()) SWIG_fail;
  }
  $1 = tmp;
}

/* -------------------------------------------------------------------------
 * double[3] as an OUTPUT vector: no Python input, returned as a list.
 * Applied by name to the genuine output arrays only.
 * ---------------------------------------------------------------------- */
%typemap(in, numinputs=0) double VEC3OUT[3] (double tmp[3]) {
  $1 = tmp;
}
%typemap(argout) double VEC3OUT[3] {
  PyObject *lst = PyList_New(3);
  if (!lst) SWIG_fail;
  for (Py_ssize_t i = 0; i < 3; ++i) {
    PyList_SET_ITEM(lst, i, PyFloat_FromDouble($1[i]));
  }
  $result = SWIG_AppendOutput($result, lst);
}

/* outvec/vecout are the dedicated output arrays for rotations, cross, norm,
 * matvecmult. vec1/vec2/r/v/a/x/y are inputs and keep the default double[3]
 * in-typemap. Note: addvec/addvec3 use vec3/vec4 ambiguously (vec3 is OUTPUT
 * in addvec but INPUT in addvec3), so those two are ignored and replaced with
 * inline wrappers (see bottom) rather than blanket-applied by name. */
%apply double VEC3OUT[3] {
  double outvec[3], double vecout[3]
};

/* -------------------------------------------------------------------------
 * Scalar reference outputs -> appended to the Python return tuple.
 * Only by-reference parameters that are genuine outputs are listed. The
 * jday/jdayall family take year/mon/day/hr/minute *by value* (inputs), so
 * those names are unaffected by these &OUTPUT applies.
 * ---------------------------------------------------------------------- */
%apply double &OUTPUT {
  double &jd, double &jdFrac, double &sec, double &days,
  double &acu0, double &acu1, double &acu2, double &acu3,
  double &r1r, double &r1i, double &r2r, double &r2i, double &r3r, double &r3i,
  double &ut1, double &tut1, double &jdut1, double &jdut1Frac, double &utc,
  double &tai, double &tt, double &ttt, double &jdtt, double &jdttFrac,
  double &tcg, double &tdb, double &ttdb, double &jdtdb, double &jdtdbFrac,
  double &tcb
};
%apply int &OUTPUT {
  int &mon, int &day, int &hr, int &minute, int &year
};

/* -------------------------------------------------------------------------
 * Functions omitted from this interface.
 * ---------------------------------------------------------------------- */
%ignore MathTimeLib::writevec;     /* char title[10] arg; printf-only, void */
%ignore MathTimeLib::writemat;     /* const char matname[30] arg; printf-only */
%ignore MathTimeLib::writeexpmat;  /* const char matname[30] arg; printf-only */
%ignore MathTimeLib::getIntMonth;  /* char instr[3] input parsing; awkward */
%ignore MathTimeLib::getIntDay;    /* char instr[3] input parsing; awkward */
%ignore MathTimeLib::hms_sec;      /* int&/double& are bidirectional (edirection) */
%ignore MathTimeLib::hms_ut;       /* int&/double& are bidirectional (edirection) */
%ignore MathTimeLib::hms_rad;      /* int&/double& are bidirectional (edirection) */
%ignore MathTimeLib::dms_rad;      /* int&/double& are bidirectional (edirection) */
%ignore MathTimeLib::addvec;       /* vec3 is OUTPUT here but INPUT in addvec3 */
%ignore MathTimeLib::addvec3;      /* vec3 is INPUT here but OUTPUT in addvec */
%ignore MathTimeLib::Percentile;   /* header decl (double sequence) mismatches
                                      .cpp def (double sequence[15]) -> no symbol */

/* Functions whose matrix result is returned via a std::vector<vector<double>>&
 * (or vector&) out-parameter. SWIG has no built-in OUTPUT typemap for these, so
 * the raw versions would force the caller to pass a pre-sized matrix. They are
 * ignored here and replaced with inline wrappers (below) that allocate the
 * result internally and RETURN it Pythonically. */
%ignore MathTimeLib::rot1mat;
%ignore MathTimeLib::rot2mat;
%ignore MathTimeLib::rot3mat;
%ignore MathTimeLib::matinverse;
%ignore MathTimeLib::determinant;
%ignore MathTimeLib::matvecmult;
%ignore MathTimeLib::matmult;
%ignore MathTimeLib::vecouter;
%ignore MathTimeLib::matequal;
%ignore MathTimeLib::matscale;
%ignore MathTimeLib::matadd;
%ignore MathTimeLib::matsub;
%ignore MathTimeLib::mattrans;
%ignore MathTimeLib::cholesky;
%ignore MathTimeLib::ludecomp;     /* lu/indexx are in/out; awkward by ref */
%ignore MathTimeLib::lubksub;      /* b is in/out; awkward by ref */

/* Surface the whole header. */
%include "MathTimeLib.h"

%exception {
  try {
    $action
  } catch (const std::invalid_argument& e) {
    SWIG_exception_fail(SWIG_ValueError, e.what());
  }
}

/* Pythonic addvec/addvec3 with uniquely-named output arrays so the VEC3OUT
 * typemap applies only to the result, not the input vectors. */
%inline %{
static void addvec(double a1, double vec1[3], double a2, double vec2[3],
                   double outvec[3]) {
  MathTimeLib::addvec(a1, vec1, a2, vec2, outvec);
}
static void addvec3(double a1, double vec1[3], double a2, double vec2[3],
                    double a3, double vec3[3], double outvec[3]) {
  MathTimeLib::addvec3(a1, vec1, a2, vec2, a3, vec3, outvec);
}

/* --- Matrix-returning wrappers: allocate the result and return it. ------ */
typedef std::vector< std::vector<double> > Matrix;

static Matrix rot1mat(double xval) {
  Matrix m; MathTimeLib::rot1mat(xval, m); return m;
}
static Matrix rot2mat(double xval) {
  Matrix m; MathTimeLib::rot2mat(xval, m); return m;
}
static Matrix rot3mat(double xval) {
  Matrix m; MathTimeLib::rot3mat(xval, m); return m;
}
static double determinant(Matrix mat, int order) {
  check_shape(mat, order, order);
  return MathTimeLib::determinant(mat, order);
}
static void matvecmult(Matrix mat, double vec[3], double vecout[3]) {
  check_shape(mat, 3, 3);
  MathTimeLib::matvecmult(mat, vec, vecout);
}
static Matrix matinverse(Matrix mat, int order) {
  check_shape(mat, order, order);
  Matrix inv; MathTimeLib::matinverse(mat, order, inv); return inv;
}
static Matrix mattrans(Matrix mat1, int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  Matrix mat2; MathTimeLib::mattrans(mat1, mat2, mat1r, mat1c); return mat2;
}
static Matrix matmult(Matrix mat1, Matrix mat2, int mat1r, int mat1c, int mat2c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1c, mat2c);
  Matrix mat3; MathTimeLib::matmult(mat1, mat2, mat3, mat1r, mat1c, mat2c);
  return mat3;
}
static Matrix matadd(Matrix mat1, Matrix mat2, int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1r, mat1c);
  Matrix mat3; MathTimeLib::matadd(mat1, mat2, mat1r, mat1c, mat3); return mat3;
}
static Matrix matsub(Matrix mat1, Matrix mat2, int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1r, mat1c);
  Matrix mat3; MathTimeLib::matsub(mat1, mat2, mat1r, mat1c, mat3); return mat3;
}
static Matrix matscale(Matrix mat1, int matr, int matc, double scale) {
  check_shape(mat1, matr, matc);
  Matrix mat2; MathTimeLib::matscale(mat1, matr, matc, scale, mat2); return mat2;
}
static Matrix matequal(Matrix mat1, int matr) {
  check_shape(mat1, matr, matr);
  Matrix mat2; MathTimeLib::matequal(mat1, matr, mat2); return mat2;
}
static Matrix vecouter(double vec1[3], double vec2[3]) {
  Matrix m; MathTimeLib::vecouter(vec1, vec2, m); return m;
}
static Matrix cholesky(Matrix a, int n) {
  check_shape(a, n, n);
  Matrix r; MathTimeLib::cholesky(a, n, r); return r;
}
%}

/* Re-expose the namespace #define constants as module attributes. They are
 * preprocessor macros in the header (SWIG flags them as "bad constant value"
 * and drops them), so we attach clean Python-level values to the module. */
%pythoncode %{
pi        = 3.14159265358979323846
twopi     = 6.28318530717958647692
infinite  = 999999.9
undefined = 999999.1
%}
