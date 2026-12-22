%module ValladoDtm

%{
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include "DTM_12.h"

struct DtmResult {
    double ro;
    double tz;
    double tinf;
    double tp120;
    double wmm;
    double d_h;
    double d_he;
    double d_o;
    double d_n2;
    double d_o2;
};

static void load_pardtm(pardtmtype& pardtm,
                        const std::string& coeff_path,
                        const std::string& unc1_path,
                        const std::string& unc2_path,
                        const std::string& unc3_path)
{
    const char* paths[4] = { coeff_path.c_str(), unc1_path.c_str(),
                             unc2_path.c_str(), unc3_path.c_str() };
    for (int i = 0; i < 4; ++i) {
        if (std::strlen(paths[i]) >= 100) {
            throw std::invalid_argument("DTM paths must fit in 99 bytes");
        }
        std::FILE* fp = std::fopen(paths[i], "r");
        if (!fp) {
            throw std::runtime_error(std::string("DTM data file not found or unreadable: ") + paths[i]);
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
    p_out[0] = '\0';

    static double nomgrid[25][19];
    static double kp_scale[25][19];
    static double alt_scale[25][19];

    DTM_12::DTMInit(p_unc1, p_unc2, p_unc3, p_in, p_out, 0,
                    nomgrid, kp_scale, alt_scale, pardtm);
}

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

    plgdtmtype plgdtm;
    hlocaltype hlocal;
    eclipttype eclipt;
    datmotype datmo;
    constype cons;

    double farr[3]  = { 0.0, f,    f    };
    double fbarr[3] = { 0.0, fbar, fbar };
    double akp[5]   = { 0.0, akp1, 0.0, akp2, 0.0 };

    double tz = 0.0, tinf = 0.0, tp120 = 0.0, ro = 0.0, wmm = 0.0;
    double d[7] = {};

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

%include "../common_ruby.i"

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
