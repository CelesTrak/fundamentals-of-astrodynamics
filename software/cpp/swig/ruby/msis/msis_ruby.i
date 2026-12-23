%module ValladoMsis

%{
#include <cstring>
#include "MSIS_Vers.h"
using namespace MSIS_Vers;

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

%include "../common_ruby.i"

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

%include "MSIS_Vers.h"

%extend cswtype {
    std::vector<int> sw_list() {
        return std::vector<int>($self->sw, $self->sw + 26);
    }
    std::vector<int> swc_list() {
        return std::vector<int>($self->swc, $self->swc + 26);
    }
}

%inline %{
static msistype make_model() {
    msistype m = {};
    MSIS_Vers::msis00init(m);
    return m;
}

static void _fill_ap(const std::vector<double>& ap, double ap8[8]) {
    for (int i = 0; i < 8; ++i) ap8[i] = 0.0;
    if (ap.size() == 7) {
        for (size_t i = 0; i < 7; ++i) ap8[i + 1] = ap[i];
    } else if (ap.size() == 8) {
        for (size_t i = 0; i < 8; ++i) ap8[i] = ap[i];
    } else {
        throw std::runtime_error("ap must be an Array of length 7 or 8");
    }
}

static std::vector< std::vector<double> > _dt_result(const double d[10], const double t[3]) {
    std::vector< std::vector<double> > out(2);
    out[0].assign(d, d + 10);
    out[1].assign(t, t + 3);
    return out;
}

static std::vector< std::vector<double> >
gtd7(msistype& msis00r, int iyd, double sec, double alt,
     double glat, double glong, double stl,
     double f107a, double f107, std::vector<double> ap, int mass) {
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    double ap8[8], d[10] = {}, t[3] = {};
    _fill_ap(ap, ap8);
    MSIS_Vers::gtd7(msis00r, lpoly, fit, lsqv, iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, mass, d, t);
    return _dt_result(d, t);
}

static std::vector< std::vector<double> >
gtd7d(msistype& msis00r, int iyd, double sec, double alt,
      double glat, double glong, double stl,
      double f107a, double f107, std::vector<double> ap, int mass) {
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    double ap8[8], d[10] = {}, t[3] = {};
    _fill_ap(ap, ap8);
    MSIS_Vers::gtd7d(msis00r, lpoly, fit, lsqv, iyd, sec, alt, glat, glong, stl,
                     f107a, f107, ap8, mass, d, t);
    return _dt_result(d, t);
}

static std::vector< std::vector<double> >
gts7(msistype& msis00r, int iyd, double sec, double alt,
     double glat, double glong, double stl,
     double f107a, double f107, std::vector<double> ap, int mass) {
    lpolytype lpoly = {};
    lsqvtype lsqv = {};
    double ap8[8], d[10] = {}, t[3] = {};
    _fill_ap(ap, ap8);
    MSIS_Vers::gts7(msis00r, lpoly, lsqv, iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, mass, d, t);
    return _dt_result(d, t);
}

static std::vector< std::vector<double> >
ghp7(msistype& msis00r, int iyd, double sec, double alt,
     double glat, double glong, double stl,
     double f107a, double f107, std::vector<double> ap, double press) {
    lpolytype lpoly = {};
    fittype fit = {};
    lsqvtype lsqv = {};
    double ap8[8], d[10] = {}, t[3] = {};
    _fill_ap(ap, ap8);
    MSIS_Vers::ghp7(msis00r, lpoly, fit, lsqv, iyd, sec, alt, glat, glong, stl,
                    f107a, f107, ap8, d, t, press);
    return _dt_result(d, t);
}
%}
