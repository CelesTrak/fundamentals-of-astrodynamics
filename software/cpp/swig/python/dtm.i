/* ============================================================================
 * dtm.i  --  SWIG interface for Vallado's DTM-2012 atmospheric density model.
 *
 * Wraps the DTM_12 namespace declared in DTM_12.h. The raw C++ API is
 * built around scratch struct buffers (plgdtmtype, hlocaltype, ...), C arrays
 * (double f[3], double d[7]) and reference outputs (double&). Driving it
 * directly from Python is awkward, so this module provides a small hand-written
 * helper, dtm2012_density(), that:
 *
 *   1. loads the DTM-2012 coefficient file (dtm_2012_NF.dat) via DTMInit, and
 *   2. evaluates dtm2012() at a single point, returning a DtmResult struct.
 *
 * The lower-level namespace helpers (a2K, local_solar_time, day_of_year,
 * hms2hr, leap_day, linear_interpolation, ...) are also surfaced for convenience
 * via %include of the header.
 *
 * NOTE on DTMInit: it always opens THREE density-uncertainty grid files
 * (PATH_TO_DEN_UNC_1/2/3) and fgets() them with no NULL check, so those paths
 * must point at openable files even when only the density model is needed. The
 * helper takes their paths as arguments; the test harness supplies small
 * well-formed stand-ins. Their contents only feed density_uncertainty(), never
 * dtm2012(), so they do not affect the density/temperature results here.
 * ==========================================================================*/

%module(docstring="Python bindings for Vallado's DTM-2012 atmospheric density model.") dtm

%{
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include "DTM_12.h"

/* Result of a single DTM-2012 evaluation. */
struct DtmResult {
    double ro;     /* total mass density            [g/cm^3]      */
    double tz;     /* temperature at altitude       [K]           */
    double tinf;   /* exospheric temperature        [K]           */
    double tp120;  /* temperature gradient at 120km [K/km]        */
    double wmm;    /* mean molecular mass           [g/mol]       */
    double d_h;    /* atomic hydrogen  number density             */
    double d_he;   /* helium           number density             */
    double d_o;    /* atomic oxygen    number density             */
    double d_n2;   /* molecular nitrogen number density           */
    double d_o2;   /* molecular oxygen number density             */
};

/* Load the DTM-2012 coefficient file into pardtm. Throws std::runtime_error
 * (surfaced to Python as RuntimeError) if any required file cannot be opened. */
static void load_pardtm(pardtmtype& pardtm,
                        const std::string& coeff_path,
                        const std::string& unc1_path,
                        const std::string& unc2_path,
                        const std::string& unc3_path)
{
    /* Fail fast & cleanly on missing files: DTMInit itself does no NULL check
     * and would otherwise crash on a bad path. */
    const char* paths[4] = { coeff_path.c_str(), unc1_path.c_str(),
                             unc2_path.c_str(), unc3_path.c_str() };
    for (int i = 0; i < 4; ++i) {
        if (std::strlen(paths[i]) >= 100)
            throw std::runtime_error("DTM paths must fit in 99 bytes");
        std::FILE* fp = std::fopen(paths[i], "r");
        if (!fp) {
            throw std::runtime_error(std::string("DTM data file not found or "
                                     "unreadable: ") + paths[i]);
        }
        std::fclose(fp);
    }

    char p_unc1[100], p_unc2[100], p_unc3[100], p_in[100], p_out[100];
    std::strncpy(p_unc1, unc1_path.c_str(), sizeof(p_unc1) - 1);
    p_unc1[sizeof(p_unc1) - 1] = '\0';
    std::strncpy(p_unc2, unc2_path.c_str(), sizeof(p_unc2) - 1);
    p_unc2[sizeof(p_unc2) - 1] = '\0';
    std::strncpy(p_unc3, unc3_path.c_str(), sizeof(p_unc3) - 1);
    p_unc3[sizeof(p_unc3) - 1] = '\0';
    std::strncpy(p_in, coeff_path.c_str(), sizeof(p_in) - 1);
    p_in[sizeof(p_in) - 1] = '\0';
    p_out[0] = '\0';  /* IVERIF == 0 -> no output file is written */

    static double nomgrid[25][19];
    static double kp_scale[25][19];
    static double alt_scale[25][19];

    DTM_12::DTMInit(p_unc1, p_unc2, p_unc3, p_in, p_out, /*IVERIF=*/0,
                    nomgrid, kp_scale, alt_scale, pardtm);
}

/* Evaluate the DTM-2012 model at one point.
 *
 *   coeff_path, unc1/2/3_path : data-file paths (see header note above)
 *   dayofyear : day of year, fractional [1, 366]
 *   alt_km    : geodetic altitude          [km]
 *   lat_rad   : geodetic latitude          [rad]
 *   lon_rad   : longitude                  [rad]
 *   hl_rad    : local solar time as hour angle [rad]  (0 .. 2*pi)
 *   f         : instantaneous solar flux   (F10.7)
 *   fbar      : 81-day mean solar flux      (F10.7 mean)
 *   akp1, akp2: geomagnetic activity (3-hr and daily Kp-derived am indices)
 */
static DtmResult dtm2012_density(const std::string& coeff_path,
                                 const std::string& unc1_path,
                                 const std::string& unc2_path,
                                 const std::string& unc3_path,
                                 double dayofyear,
                                 double alt_km,
                                 double lat_rad,
                                 double lon_rad,
                                 double hl_rad,
                                 double f, double fbar,
                                 double akp1, double akp2)
{
    pardtmtype pardtm;
    load_pardtm(pardtm, coeff_path, unc1_path, unc2_path, unc3_path);

    /* Scratch buffers required by the dtm2012 signature. */
    plgdtmtype plgdtm;
    hlocaltype hlocal;
    eclipttype eclipt;
    datmotype  datmo;
    constype   cons;

    /* Flux/geomagnetic arrays are 1-indexed in the Fortran-derived code. */
    double farr[3]  = { 0.0, f,    f    };
    double fbarr[3] = { 0.0, fbar, fbar };
    double akp[5]   = { 0.0, akp1, 0.0, akp2, 0.0 };

    double tz = 0.0, tinf = 0.0, tp120 = 0.0, ro = 0.0, wmm = 0.0;
    double d[7] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    DTM_12::dtm2012(plgdtm, hlocal, eclipt, datmo, cons, pardtm,
                    dayofyear, farr, fbarr, akp, alt_km, hl_rad,
                    lat_rad, lon_rad,
                    tz, tinf, tp120, ro, d, wmm);

    DtmResult r;
    r.ro = ro; r.tz = tz; r.tinf = tinf; r.tp120 = tp120; r.wmm = wmm;
    r.d_h = d[1]; r.d_he = d[2]; r.d_o = d[3]; r.d_n2 = d[4]; r.d_o2 = d[5];
    return r;
}
%}

%include "exception.i"
%include "std_string.i"

/* Turn the C++ exception from a missing data file into a Python RuntimeError. */
%exception {
  try {
    $action
  } catch (const std::exception& e) {
    SWIG_exception(SWIG_RuntimeError, e.what());
  }
}

/* ---- result struct + helpers (defined in the %{ ... %} block above) ------- */
struct DtmResult {
    double ro, tz, tinf, tp120, wmm;
    double d_h, d_he, d_o, d_n2, d_o2;
};

static DtmResult dtm2012_density(const std::string& coeff_path,
                                 const std::string& unc1_path,
                                 const std::string& unc2_path,
                                 const std::string& unc3_path,
                                 double dayofyear,
                                 double alt_km,
                                 double lat_rad,
                                 double lon_rad,
                                 double hl_rad,
                                 double f, double fbar,
                                 double akp1, double akp2);

/* ---- low-level scalar helpers worth exposing -----------------------------
 * We deliberately do NOT %include the whole DTM_12.h here: it declares many
 * functions that take large struct buffers / 2-D C arrays whose SWIG proxies
 * add no value for Python users and only risk header/impl mismatches. We
 * surface just the self-contained scalar utilities. The reference-output
 * variants (DJ2000 / JD2000 with int&/double& outs) are intentionally omitted
 * to keep the surface minimal; dtm2012_density() is the primary entry point.
 * -------------------------------------------------------------------------- */
%ignore DTM_12::fatal_error;
%ignore DTM_12::warning;

namespace DTM_12 {
    double a2K(double a);
    double local_solar_time(double longitude, int hour, int minute, double sec);
    int    leap_day(int year);
    double linear_interpolation(double x1, double y1, double x2, double y2, double x);
    double hms2hr(int hr, int mins, double sec);
    int    day_of_year(int day, int month, int year);
    bool   mdyhms_ok(int day, int month, int year, int hour, int minute, double second);
}
