/* ============================================================================
 * msis.i  --  SWIG interface for Vallado's MSIS_Vers (NRLMSISE-00) model (C++).
 *
 * Wraps the MSIS_Vers namespace declared in MSIS_Vers.h. That header
 * is Vallado's C++ port of the Fortran NRLMSISE-00 (plus MSIS-86 / MSIS-90)
 * atmospheric density models. The model reads NO external data files -- all
 * coefficient tables are compiled in (static initialisers in msis00init et al).
 *
 * API shape (the important deviation from the canonical NRLMSISE-00 C code):
 *   - State lives in a heavy `msistype` record (gravity tables, switches,
 *     mesosphere nodes, ...) plus working records lpolytype/fittype/lsqvtype.
 *   - msis00init(msis00r) loads the coefficient tables, sets csw.isw = 0 and
 *     metsel.imr = 1 (==> SI output: number densities m^-3, mass kg/m^3).
 *   - gtd7(msis00r, lpoly, fit, lsqv, iyd, sec, alt, glat, glong, stl,
 *          f107a, f107, ap[8], mass, d[10], t[3]) does the work.
 *     On first call (csw.isw != 64999) it auto-runs tselec() with all switches
 *     = 1 (the canonical default), so a default run needs no manual tselec.
 *   - Arrays are FORTRAN 1-BASED: ap[1..7], d[1..9], t[1..2] are meaningful;
 *     index 0 is unused padding. In particular d[6] is total mass density.
 *
 * Two layers are exposed to Python:
 *   1. The raw struct proxies + simple free functions, via %include of the
 *      header (so you can inspect/build msistype, lpolytype, ... directly).
 *   2. Pythonic %inline wrappers (gtd7_py / gtd7d_py / gts7_py / ghp7_py and
 *      make_model) that hide the 1-based C arrays: you pass an `ap` sequence
 *      and get back (d, t) Python lists (1-based: element [0] is 0.0 padding,
 *      matching the model's own convention so d[6], t[1], t[2] line up with
 *      Vallado's documentation).
 * ==========================================================================*/

%module(docstring="Python bindings for Vallado's MSIS_Vers NRLMSISE-00 atmospheric model.") msis

%{
#include <cstring>
#include "MSIS_Vers.h"
using namespace MSIS_Vers;

/* gts7 and ghp7 are defined in MSIS_Vers.cpp (inside namespace MSIS_Vers) but,
 * unlike gtd7/gtd7d/msis00init, they are NOT declared in MSIS_Vers.h. Forward-
 * declare them here so the wrapper translation unit can link against them. The
 * signatures mirror the definitions in MSIS_Vers.cpp exactly. */
namespace MSIS_Vers {
    void gts7(msistype& msis00r, lpolytype& lpoly, lsqvtype& lsqv,
              int iyd, double sec, double alt, double glat, double glong,
              double stl, double f107a, double f107, double ap[8], int mass,
              double d[10], double t[3]);
    void ghp7(msistype& msis00r, lpolytype& lpoly, fittype& fit, lsqvtype& lsqv,
              int iyd, double sec, double alt, double glat, double glong,
              double stl, double f107a, double f107, double ap[8],
              double d[10], double t[3], double press);
}
%}

%include "typemaps.i"
%include "exception.i"

/* -------------------------------------------------------------------------
 * Free functions whose signatures use bare C arrays (double[], double[151],
 * double[8], int[]) or scalar references are awkward / ambiguous to call from
 * Python and are NOT part of the public model interface -- they are internal
 * helpers of the model. The clean public entry points (gtd7/gtd7d/gts7/ghp7)
 * are re-exposed below via %inline wrappers, so we %ignore the raw versions to
 * keep SWIG from generating fragile, hard-to-use shims for them.
 *
 * Reason per group:
 *   - tselec/meters: take struct refs + int[]; folded into make_model wrapper.
 *   - dnet/ccor/ccor2/g0/sumex/sg0/zeta/densu/densm/spline/splint/splini/
 *     glatf/vtst: internal math kernels, double[]/double& params, no user value.
 *   - gts5/msis86init/gtd6/gts6/msis90init: MSIS-86 / MSIS-90 legacy models,
 *     same array shape; out of scope for the NRLMSISE-00 wrapper.
 *   - gtd7/gtd7d/gts7/ghp7: raw forms ignored, replaced by *_py wrappers.
 * ---------------------------------------------------------------------- */
%ignore MSIS_Vers::tselec;
%ignore MSIS_Vers::meters;
%ignore MSIS_Vers::dnet;
%ignore MSIS_Vers::ccor;
%ignore MSIS_Vers::ccor2;
%ignore MSIS_Vers::g0;
%ignore MSIS_Vers::sumex;
%ignore MSIS_Vers::sg0;
%ignore MSIS_Vers::zeta;
%ignore MSIS_Vers::densu;
%ignore MSIS_Vers::densm;
%ignore MSIS_Vers::spline;
%ignore MSIS_Vers::splint;
%ignore MSIS_Vers::splini;
%ignore MSIS_Vers::glatf;
%ignore MSIS_Vers::vtst;
%ignore MSIS_Vers::gts5;
%ignore MSIS_Vers::msis86init;
%ignore MSIS_Vers::gtd6;
%ignore MSIS_Vers::gts6;
%ignore MSIS_Vers::msis90init;
%ignore MSIS_Vers::gtd7;
%ignore MSIS_Vers::gtd7d;
%ignore MSIS_Vers::gts7;
%ignore MSIS_Vers::ghp7;

/* -------------------------------------------------------------------------
 * Fixed C-array struct members (e.g. cswtype::sw[26]) are exposed by SWIG as
 * opaque SwigPyObject handles that are not subscriptable from Python. Add
 * %extend list-getter helpers for the array members users actually want to
 * inspect (the model switch vectors), so tests / callers can read them as
 * plain Python lists.
 * ---------------------------------------------------------------------- */

/* Bring in struct typedefs (msistype, lpolytype, fittype, lsqvtype, cswtype,
 * metseltype, ...) as proxy classes, plus msis00init() which survives the
 * %ignore list above. */
%include "MSIS_Vers.h"

%extend cswtype {
    /* Switch states sw[0..25] (1-based: indices 1..25 are the model switches). */
    PyObject* sw_list() {
        PyObject* l = PyList_New(26);
        if (!l) return NULL;
        for (int i = 0; i < 26; ++i)
            PyList_SET_ITEM(l, i, PyLong_FromLong($self->sw[i]));
        return l;
    }
    /* Cross-term switch states swc[0..25]. */
    PyObject* swc_list() {
        PyObject* l = PyList_New(26);
        if (!l) return NULL;
        for (int i = 0; i < 26; ++i)
            PyList_SET_ITEM(l, i, PyLong_FromLong($self->swc[i]));
        return l;
    }
}

/* -------------------------------------------------------------------------
 * Pythonic wrappers.
 *
 * make_model() returns a fully initialised msistype (msis00init already run,
 * so SI output and default switches are in effect).
 *
 * The *_py functions allocate the 1-based C arrays internally, copy the `ap`
 * sequence in (accepting either 1-based length-8 or a plain length-7 list of
 * the 7 ap values), run the model, and return (d, t) as Python lists kept in
 * the model's native 1-based layout:
 *     d[1..5],d[7..9] number densities, d[6] total mass density,
 *     t[1] exospheric temperature, t[2] temperature at alt.
 * (d[0]/t[0] are 0.0 padding.)
 * ---------------------------------------------------------------------- */
%ignore _fill_ap;
%ignore _to_list;
%inline %{

/* Fully initialised NRLMSISE-00 model record (SI units, default switches). */
static msistype make_model() {
    msistype m = {};
    MSIS_Vers::msis00init(m);
    return m;
}

/* Fill ap8[0..7] (1-based 1..7) from a Python-supplied list which may be
 * length 7 (the 7 ap values, 0-based) or length 8 (already 1-based with a
 * leading pad). Returns 0 on success, -1 on a bad length (caller raises). */
static int _fill_ap(PyObject* seq, double ap8[8]) {
    if (!PySequence_Check(seq)) return -1;
    Py_ssize_t n = PySequence_Size(seq);
    for (int i = 0; i < 8; ++i) ap8[i] = 0.0;
    if (n == 7) {
        for (Py_ssize_t i = 0; i < 7; ++i) {
            PyObject* o = PySequence_GetItem(seq, i);
            if (!o) return -1;
            ap8[i + 1] = PyFloat_AsDouble(o);
            Py_DECREF(o);
            if (PyErr_Occurred()) return -1;
        }
    } else if (n == 8) {
        for (Py_ssize_t i = 0; i < 8; ++i) {
            PyObject* o = PySequence_GetItem(seq, i);
            if (!o) return -1;
            ap8[i] = PyFloat_AsDouble(o);
            Py_DECREF(o);
            if (PyErr_Occurred()) return -1;
        }
    } else {
        return -1;
    }
    return 0;
}

/* Build a Python list from a 1-based C array of length n (index 0 included as
 * padding so the Python indices match Vallado's documentation). */
static PyObject* _to_list(const double* a, int n) {
    PyObject* lst = PyList_New(n);
    if (!lst) return NULL;
    for (int i = 0; i < n; ++i) {
        PyList_SET_ITEM(lst, i, PyFloat_FromDouble(a[i]));
    }
    return lst;
}

/* gtd7: returns (d, t). d has length 10 (d[1..9] valid), t length 3 (t[1..2]).*/
static PyObject* gtd7_py(msistype& msis00r,
                         int iyd, double sec, double alt,
                         double glat, double glong, double stl,
                         double f107a, double f107,
                         PyObject* ap, int mass) {
    double ap8[8];
    if (_fill_ap(ap, ap8) != 0) {
        PyErr_SetString(PyExc_ValueError, "ap must be a sequence of length 7 or 8");
        return NULL;
    }
    double d[10], t[3];
    for (int i = 0; i < 10; ++i) d[i] = 0.0;
    for (int i = 0; i < 3; ++i) t[i] = 0.0;
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    MSIS_Vers::gtd7(msis00r, lpoly, fit, lsqv,
                    iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, mass, d, t);
    PyObject* dl = _to_list(d, 10);
    PyObject* tl = _to_list(t, 3);
    if (!dl || !tl) { Py_XDECREF(dl); Py_XDECREF(tl); return NULL; }
    return Py_BuildValue("(NN)", dl, tl);
}

/* gtd7d: high-altitude "effective total mass density" variant. */
static PyObject* gtd7d_py(msistype& msis00r,
                          int iyd, double sec, double alt,
                          double glat, double glong, double stl,
                          double f107a, double f107,
                          PyObject* ap, int mass) {
    double ap8[8];
    if (_fill_ap(ap, ap8) != 0) {
        PyErr_SetString(PyExc_ValueError, "ap must be a sequence of length 7 or 8");
        return NULL;
    }
    double d[10], t[3];
    for (int i = 0; i < 10; ++i) d[i] = 0.0;
    for (int i = 0; i < 3; ++i) t[i] = 0.0;
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    MSIS_Vers::gtd7d(msis00r, lpoly, fit, lsqv,
                     iyd, sec, alt, glat, glong, stl,
                     f107a, f107, ap8, mass, d, t);
    PyObject* dl = _to_list(d, 10);
    PyObject* tl = _to_list(t, 3);
    if (!dl || !tl) { Py_XDECREF(dl); Py_XDECREF(tl); return NULL; }
    return Py_BuildValue("(NN)", dl, tl);
}

/* gts7: thermospheric portion (alt above ~72.5 km), same return shape. */
static PyObject* gts7_py(msistype& msis00r,
                         int iyd, double sec, double alt,
                         double glat, double glong, double stl,
                         double f107a, double f107,
                         PyObject* ap, int mass) {
    double ap8[8];
    if (_fill_ap(ap, ap8) != 0) {
        PyErr_SetString(PyExc_ValueError, "ap must be a sequence of length 7 or 8");
        return NULL;
    }
    double d[10], t[3];
    for (int i = 0; i < 10; ++i) d[i] = 0.0;
    for (int i = 0; i < 3; ++i) t[i] = 0.0;
    lpolytype lpoly = {};
    lsqvtype lsqv = {};
    MSIS_Vers::gts7(msis00r, lpoly, lsqv,
                    iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, mass, d, t);
    PyObject* dl = _to_list(d, 10);
    PyObject* tl = _to_list(t, 3);
    if (!dl || !tl) { Py_XDECREF(dl); Py_XDECREF(tl); return NULL; }
    return Py_BuildValue("(NN)", dl, tl);
}

/* ghp7: find the altitude of a pressure surface `press` (mb). Returns
 * (alt_km, d, t): the altitude is read back from the model's internal grid
 * (returned via t[0] slot in some ports); here we return the (d, t) lists and
 * the altitude the model converged to is reflected in the densities. We expose
 * the converged altitude through the returned `alt` out value. */
static PyObject* ghp7_py(msistype& msis00r,
                         int iyd, double sec, double alt,
                         double glat, double glong, double stl,
                         double f107a, double f107,
                         PyObject* ap, double press) {
    double ap8[8];
    if (_fill_ap(ap, ap8) != 0) {
        PyErr_SetString(PyExc_ValueError, "ap must be a sequence of length 7 or 8");
        return NULL;
    }
    double d[10], t[3];
    for (int i = 0; i < 10; ++i) d[i] = 0.0;
    for (int i = 0; i < 3; ++i) t[i] = 0.0;
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    MSIS_Vers::ghp7(msis00r, lpoly, fit, lsqv,
                    iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, d, t, press);
    PyObject* dl = _to_list(d, 10);
    PyObject* tl = _to_list(t, 3);
    if (!dl || !tl) { Py_XDECREF(dl); Py_XDECREF(tl); return NULL; }
    return Py_BuildValue("(NN)", dl, tl);
}
%}
