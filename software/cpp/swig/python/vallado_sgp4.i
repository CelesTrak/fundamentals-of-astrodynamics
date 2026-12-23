/* ============================================================================
 * vallado_sgp4.i  --  SWIG interface for Vallado's SGP4 propagator (C++).
 *
 * Wraps the SGP4Funcs namespace declared in SGP4.h:
 *   - elsetrec            satellite element record (struct -> proxy class)
 *   - gravconsttype       wgs72old / wgs72 / wgs84 gravity models
 *   - twoline2rv          parse a TLE and initialise an elsetrec
 *   - sgp4 / sgp4init     propagate / initialise
 *   - getgravconst        gravity-model constants
 *   - gstime_SGP4         Greenwich sidereal time
 *   - jday/invjday/days2mdhms_SGP4   calendar <-> Julian date helpers
 *   - rv2coe_SGP4         state vector -> classical orbital elements
 *   - mag/dot/cross/angle/newtonnu_SGP4  vector / anomaly helpers
 *
 * The raw C++ API uses C arrays (double[3]) and reference outputs (double&,
 * int&). The typemaps below make these Pythonic:
 *   - input  double[3]  <- any length-3 Python sequence
 *   - output double[3]  -> returned as a Python list
 *   - double& / int&    -> appended to the Python return tuple
 *   - char[130]/char[6] <- Python str
 * ==========================================================================*/

%module(docstring="Python bindings for Vallado's SGP4 satellite propagator.") vallado_sgp4

%{
#include <cstring>
#include "SGP4.h"
%}

%include "typemaps.i"
%include "exception.i"

/* -------------------------------------------------------------------------
 * char buffers used as inputs (TLE lines, satellite number).
 * ---------------------------------------------------------------------- */
%typemap(in) char [130] (char tmp[130]) {
  if (!PyUnicode_Check($input)) {
    SWIG_exception_fail(SWIG_TypeError, "expected a str (TLE line)");
  }
  const char *s = PyUnicode_AsUTF8($input);
  if (!s) SWIG_fail;
  if (std::strlen(s) >= sizeof(tmp)) {
    SWIG_exception_fail(SWIG_ValueError, "input exceeds the native field width");
  }
  std::strncpy(tmp, s, sizeof(tmp) - 1);
  tmp[sizeof(tmp) - 1] = '\0';
  $1 = tmp;
}

%typemap(in) const char [6] (char tmp[6]) {
  if (!PyUnicode_Check($input)) {
    SWIG_exception_fail(SWIG_TypeError, "expected a str (satellite number)");
  }
  const char *s = PyUnicode_AsUTF8($input);
  if (!s) SWIG_fail;
  if (std::strlen(s) >= sizeof(tmp)) {
    SWIG_exception_fail(SWIG_ValueError, "input exceeds the native field width");
  }
  std::strncpy(tmp, s, sizeof(tmp) - 1);
  tmp[sizeof(tmp) - 1] = '\0';
  $1 = tmp;
}

/* -------------------------------------------------------------------------
 * double[3] as an INPUT vector: accept any length-3 Python sequence.
 * This is the default for every "double name[3]" argument.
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
 * Applied by name to the known output arrays below.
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
/* Note: "r"/"v" are *outputs* of sgp4 but *inputs* of rv2coe_SGP4, so we do
 * NOT name them here. cross_SGP4's outvec is the only blanket output array;
 * sgp4's outputs are handled by the dedicated wrapper at the bottom. */
%apply double VEC3OUT[3] { double r_out[3], double v_out[3], double outvec[3] };

/* -------------------------------------------------------------------------
 * Scalar reference outputs -> appended to the return tuple.
 * Every double&/int& parameter in SGP4.h is an output.
 * ---------------------------------------------------------------------- */
%apply double &OUTPUT {
  double &tumin, double &mus, double &radiusearthkm, double &xke,
  double &j2, double &j3, double &j4, double &j3oj2,
  double &startmfe, double &stopmfe, double &deltamin,
  double &e0, double &m,
  double &p, double &a, double &ecc, double &incl, double &omega, double &argp,
  double &nu, double &arglat, double &truelon, double &lonper,
  double &jd, double &jdFrac, double &sec
};
%apply int &OUTPUT {
  int &satnum, int &year, int &mon, int &day, int &hr, int &minute
};

/* -------------------------------------------------------------------------
 * Surface the whole header. SWIG generates the elsetrec proxy class,
 * the gravconsttype constants, and wraps every SGP4Funcs free function.
 *
 * The raw sgp4() is ignored and replaced (below) by a wrapper whose output
 * arrays use unique names, so the VEC3OUT typemap applies only to them and
 * not to rv2coe_SGP4's same-typed input arrays.
 * ---------------------------------------------------------------------- */
%ignore SGP4Funcs::sgp4;
%include "SGP4.h"

/* Pythonic sgp4: returns (ok, r, v) with r, v in km and km/s (TEME). */
%inline %{
static bool sgp4(elsetrec& satrec, double tsince,
                 double r_out[3], double v_out[3]) {
  for (int i = 0; i < 3; ++i) r_out[i] = v_out[i] = 0.0;
  return SGP4Funcs::sgp4(satrec, tsince, r_out, v_out);
}
%}
