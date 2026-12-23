/* ============================================================================
 * astrolib.i  --  SWIG interface for Vallado's AstroLib (C++).
 *
 * Wraps the free functions in `namespace AstroLib` (AstroLib.h).
 * AstroLib depends on MathTimeLib and EopSpw; at link time three PIC objects
 * are compiled and linked: AstroLib.cpp, MathTimeLib.cpp, EopSpw.cpp.
 *
 * Curated, Pythonic surface (the rest of the header is %ignore'd, see below):
 *   - anomaly:      newtone, newtonm, newtonnu
 *   - universal var: findc2c3, findfandg
 *   - sidereal:     gstime, lstime
 *   - elements:     rv2coe / coe2rv  (round-trip)
 *                   rv2eq  / eq2rv   (round-trip)
 *                   eq2coe
 *   - frames:       rv2pqw, rv2rsw, rv2ntw
 *   - propagation:  kepler
 *   - geodetic:     ecef2ll
 *
 * Typemap strategy (same family as mathtimelib.i / vallado_sgp4.i):
 *   - input  double[3]  <- any length-3 Python sequence  (DEFAULT)
 *   - double& / int&    -> appended to the Python return tuple
 *
 * NAME-COLLISION RULE: r/v (and ro/vo, r1/v1, ...) are INPUT arrays for
 * rv2coe-type funcs but OUTPUT arrays for coe2rv-type funcs.  So double[3] is
 * INPUT by default; functions whose r/v (or PQW/RSW/NTW vectors) are OUTPUT
 * are %ignore'd and replaced by clean %inline wrappers.  Those wrappers RETURN
 * their output vectors as a `Matrix` (a list-of-rows: row 0 = first vector,
 * row 1 = second vector), so there is no double[3]-output ambiguity at all and
 * the result is a single clean Python object.
 *
 * NOTE on namespace macros: AstroLib.h defines mu, mum, re, velkmps, earthrot,
 * speedoflight as preprocessor #defines *inside* the namespace, so SWIG cannot
 * surface them as module attributes automatically. They are re-exposed below.
 * ==========================================================================*/

%module(docstring="Python bindings for Vallado's AstroLib (astrodynamics).") astrolib

%{
#include <cstring>
#include "AstroLib.h"
%}

%include "typemaps.i"
%include "exception.i"
%include "std_string.i"
%include "std_vector.i"

/* std::vector <-> Python list for the types AstroLib uses. */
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
 * Scalar reference outputs -> appended to the Python return tuple.
 * Listed names are GENUINE outputs of the functions we keep / wrap.  The
 * coe2rv / eq2rv wrappers take their elements BY VALUE, so applying &OUTPUT
 * to these names is unambiguous: it only affects rv2coe / rv2eq / eq2coe and
 * the anomaly / universal-variable / sidereal helpers.
 * ---------------------------------------------------------------------- */
%apply double &OUTPUT {
  double &p, double &a, double &ecc, double &incl, double &raan, double &argp,
  double &nu, double &m, double &eccanom, double &arglat, double &truelon,
  double &lonper,
  double &n, double &af, double &ag, double &chi, double &psi,
  double &meanlonM, double &meanlonNu,
  double &c2new, double &c3new,
  double &e0,
  double &f, double &g, double &fdot, double &gdot,
  double &lst, double &gst,
  double &latgc, double &latgd, double &lon, double &hellp
};
%apply int &OUTPUT { int &fr };

/* -------------------------------------------------------------------------
 * Functions omitted from this interface.
 * ---------------------------------------------------------------------- */

/* (a) char&/char[]/file-name params or printf-style helpers. */
%ignore AstroLib::sethelp;          /* char& iauhelp is in/out toggle      */

/* (b) Require iau06data / iau80data / eOpt opt setup structs (precomputed
 *     coefficient tables from EopSpw); not usable without file init.        */
%ignore AstroLib::fundarg;
%ignore AstroLib::ddpsiddeps_dxdy;
%ignore AstroLib::gstime00;
%ignore AstroLib::iau06xysS;
%ignore AstroLib::iau06xys;
%ignore AstroLib::iau06pn;
%ignore AstroLib::precess;
%ignore AstroLib::nutation;
%ignore AstroLib::nutation00a;
%ignore AstroLib::sidereal;
%ignore AstroLib::framebias;
%ignore AstroLib::eci_ecef;
%ignore AstroLib::eci_ecef00;
%ignore AstroLib::itrf_j2k;
%ignore AstroLib::ecef_mod;
%ignore AstroLib::ecef_tod;
%ignore AstroLib::ecef_pef;
%ignore AstroLib::eci_pef;
%ignore AstroLib::eci_tod;
%ignore AstroLib::eci_mod;
%ignore AstroLib::teme_eci;
%ignore AstroLib::teme_ecef;
%ignore AstroLib::polarm;           /* matrix-by-ref output + eOpt          */

/* (c) name-collision / vector-output: replaced by %inline Matrix wrappers.  */
%ignore AstroLib::rv2coe;
%ignore AstroLib::coe2rv;
%ignore AstroLib::rv2eq;
%ignore AstroLib::eq2rv;
%ignore AstroLib::rv2pqw;
%ignore AstroLib::rv2rsw;
%ignore AstroLib::rv2ntw;
%ignore AstroLib::kepler;
%ignore AstroLib::pkepler;          /* dtsec/ndot/nddot in/out + r2/v2 out  */

/* (d) file I/O, jpldedata vectors, char buffers, FILE*, edirection
 *     bidirectional params, Sun/Moon/site/observation/lambert/gibbs.        */
%ignore AstroLib::checkhitearth;    /* char& hitearth out toggle            */
%ignore AstroLib::checkhitearthc;   /* char& hitearth out toggle            */
%ignore AstroLib::gc_gd;            /* bidirectional via edirection direct  */
%ignore AstroLib::initjplde;        /* file read: char infilename[140]      */
%ignore AstroLib::findjpldeparam;   /* char interp + jpldedata vector        */
%ignore AstroLib::sun;
%ignore AstroLib::sunmoonjpl;       /* char interp + jpldedata vector        */
%ignore AstroLib::moon;
%ignore AstroLib::site;
%ignore AstroLib::anglesgauss;      /* iau data + matrix machinery           */
%ignore AstroLib::radec_azel;       /* edirection bidirectional              */
%ignore AstroLib::radec_elatlon;    /* edirection bidirectional              */
%ignore AstroLib::rv_elatlon;       /* edirection bidirectional              */
%ignore AstroLib::rv_radec;         /* edirection bidirectional              */
%ignore AstroLib::rv_razel;         /* edirection bidirectional              */
%ignore AstroLib::rv_tradec;        /* edirection bidirectional              */
%ignore AstroLib::rvsez_razel;      /* edirection bidirectional              */
%ignore AstroLib::gibbs;            /* char error[15] out                   */
%ignore AstroLib::herrgibbs;        /* char error[15] out                   */
%ignore AstroLib::lambertumins;
%ignore AstroLib::lambertminT;
%ignore AstroLib::lambertuniv;      /* FILE* outfile                        */
%ignore AstroLib::lambhodograph;
%ignore AstroLib::lambertbattin;    /* FILE* outfile                        */
%ignore AstroLib::kbattin;          /* header-only static decl; no extern def */
%ignore AstroLib::seebattin;        /* header-only static decl; no extern def */
%ignore AstroLib::target;           /* FILE* outfile                        */

/* Surface the (curated) header. */
%include "AstroLib.h"

/* -------------------------------------------------------------------------
 * Pythonic wrappers for the r/v-output and matrix-output functions.  Each
 * returns its output vectors as a Matrix (list-of-rows): the caller unpacks
 *     r, v = coe2rv(...)            # two length-3 lists
 * This sidesteps the double[3]-output name collision entirely (no VEC3OUT
 * needed) and yields a single clean Python return value.  Frame wrappers that
 * also produce a 3x3 transform matrix return (r, v, transmat).
 * ---------------------------------------------------------------------- */
%inline %{

typedef std::vector< std::vector<double> > Matrix;

static Matrix _rv_pair(const double r[3], const double v[3]) {
  Matrix out(2, std::vector<double>(3));
  for (int i = 0; i < 3; ++i) { out[0][i] = r[i]; out[1][i] = v[i]; }
  return out;
}

/* classical orbital elements -> state vector.  returns [r, v]. */
static Matrix coe2rv(double p, double ecc, double incl, double raan,
                     double argp, double nu, double arglat, double truelon,
                     double lonper) {
  double r[3], v[3];
  AstroLib::coe2rv(p, ecc, incl, raan, argp, nu, arglat, truelon, lonper, r, v);
  return _rv_pair(r, v);
}

/* equinoctial elements -> state vector.  returns [r, v]. */
static Matrix eq2rv(double a, double af, double ag, double chi, double psi,
                    double meanlon, int fr) {
  double r[3], v[3];
  AstroLib::eq2rv(a, af, ag, chi, psi, meanlon, fr, r, v);
  return _rv_pair(r, v);
}

/* two-body (universal-variable) propagation.  returns [r, v]. */
static Matrix kepler(double ro[3], double vo[3], double dtseco) {
  double r[3], v[3];
  AstroLib::kepler(ro, vo, dtseco, r, v);
  return _rv_pair(r, v);
}

/* state vector -> perifocal (PQW) frame.  returns [rpqw, vpqw]. */
static Matrix rv2pqw(double r[3], double v[3]) {
  double rp[3], vp[3];
  AstroLib::rv2pqw(r, v, rp, vp);
  return _rv_pair(rp, vp);
}

/* state vector -> RSW frame.  returns [rrsw, vrsw, *3 transmat rows*].
 * AstroLib::rv2rsw writes transmat[i][j] directly without resizing, so the
 * caller must pass a pre-sized 3x3 matrix. */
static Matrix rv2rsw(double r[3], double v[3]) {
  double rs[3], vs[3];
  Matrix transmat(3, std::vector<double>(3, 0.0));
  AstroLib::rv2rsw(r, v, rs, vs, transmat);
  Matrix out = _rv_pair(rs, vs);
  for (size_t i = 0; i < transmat.size(); ++i) out.push_back(transmat[i]);
  return out;
}

/* state vector -> NTW frame.  returns [rntw, vntw, *3 transmat rows*].
 * Pre-sized 3x3 transmat as for rv2rsw. */
static Matrix rv2ntw(double r[3], double v[3]) {
  double rn[3], vn[3];
  Matrix transmat(3, std::vector<double>(3, 0.0));
  AstroLib::rv2ntw(r, v, rn, vn, transmat);
  Matrix out = _rv_pair(rn, vn);
  for (size_t i = 0; i < transmat.size(); ++i) out.push_back(transmat[i]);
  return out;
}

%}

/* -------------------------------------------------------------------------
 * rv2coe / rv2eq keep r/v as INPUT (the default double[3] typemap) and emit
 * their scalar element outputs via the &OUTPUT applies above, so they are
 * surfaced directly from the header (%include "AstroLib.h").  No wrapper is
 * needed for them -- only the vector-RETURNING functions get %inline wrappers.
 *
 * BUT rv2coe / rv2eq were %ignore'd (their r/v names collide with coe2rv's
 * r/v outputs in the header parse).  Re-expose them here with INPUT r/v.
 * ---------------------------------------------------------------------- */
%inline %{

/* state vector -> classical orbital elements.
 * returns (p, a, ecc, incl, raan, argp, nu, m, eccanom, arglat, truelon, lonper) */
static void rv2coe(double r[3], double v[3],
                   double& p, double& a, double& ecc, double& incl,
                   double& raan, double& argp, double& nu, double& m,
                   double& eccanom, double& arglat, double& truelon,
                   double& lonper) {
  AstroLib::rv2coe(r, v, p, a, ecc, incl, raan, argp, nu, m,
                   eccanom, arglat, truelon, lonper);
}

/* state vector -> equinoctial elements.
 * returns (a, n, af, ag, chi, psi, meanlonM, meanlonNu, fr) */
static void rv2eq(double r[3], double v[3],
                  double& a, double& n, double& af, double& ag,
                  double& chi, double& psi, double& meanlonM,
                  double& meanlonNu, int& fr) {
  AstroLib::rv2eq(r, v, a, n, af, ag, chi, psi, meanlonM, meanlonNu, fr);
}

%}

/* -------------------------------------------------------------------------
 * Re-expose the namespace #define constants as module attributes.  They are
 * preprocessor macros in the header (SWIG flags them as "bad constant value"
 * and drops them), so clean Python-level values are attached to the module.
 * ---------------------------------------------------------------------- */
%pythoncode %{
mu           = 398600.4415          # km^3/s^2  Earth gravitational parameter
mum          = 3.986004415e14       # m^3/s^2
re           = 6378.1363            # km        Earth equatorial radius
velkmps      = 7.905366149846074    # km/s
earthrot     = 7.292115e-05         # rad/s
speedoflight = 2.99792458e8         # m/s
%}
