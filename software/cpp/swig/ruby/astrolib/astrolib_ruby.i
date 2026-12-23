%module ValladoAstroLib

%{
#include <cstring>
#include "AstroLib.h"
%}

%include "../common_ruby.i"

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

%ignore AstroLib::sethelp;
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
%ignore AstroLib::polarm;
%ignore AstroLib::rv2coe;
%ignore AstroLib::coe2rv;
%ignore AstroLib::rv2eq;
%ignore AstroLib::eq2rv;
%ignore AstroLib::rv2pqw;
%ignore AstroLib::rv2rsw;
%ignore AstroLib::rv2ntw;
%ignore AstroLib::kepler;
%ignore AstroLib::pkepler;
%ignore AstroLib::checkhitearth;
%ignore AstroLib::checkhitearthc;
%ignore AstroLib::gc_gd;
%ignore AstroLib::initjplde;
%ignore AstroLib::findjpldeparam;
%ignore AstroLib::sun;
%ignore AstroLib::sunmoonjpl;
%ignore AstroLib::moon;
%ignore AstroLib::site;
%ignore AstroLib::anglesgauss;
%ignore AstroLib::radec_azel;
%ignore AstroLib::radec_elatlon;
%ignore AstroLib::rv_elatlon;
%ignore AstroLib::rv_radec;
%ignore AstroLib::rv_razel;
%ignore AstroLib::rv_tradec;
%ignore AstroLib::rvsez_razel;
%ignore AstroLib::gibbs;
%ignore AstroLib::herrgibbs;
%ignore AstroLib::lambertumins;
%ignore AstroLib::lambertminT;
%ignore AstroLib::lambertuniv;
%ignore AstroLib::lambhodograph;
%ignore AstroLib::lambertbattin;
%ignore AstroLib::kbattin;
%ignore AstroLib::seebattin;
%ignore AstroLib::target;

%include "AstroLib.h"

%inline %{
static std::vector< std::vector<double> > _rv_pair(const double r[3], const double v[3]) {
  std::vector< std::vector<double> > out(2, std::vector<double>(3));
  for (int i = 0; i < 3; ++i) { out[0][i] = r[i]; out[1][i] = v[i]; }
  return out;
}

static std::vector< std::vector<double> >
coe2rv(double p, double ecc, double incl, double raan,
       double argp, double nu, double arglat, double truelon,
       double lonper) {
  double r[3], v[3];
  AstroLib::coe2rv(p, ecc, incl, raan, argp, nu, arglat, truelon, lonper, r, v);
  return _rv_pair(r, v);
}

static std::vector< std::vector<double> >
eq2rv(double a, double af, double ag, double chi, double psi,
      double meanlon, int fr) {
  double r[3], v[3];
  AstroLib::eq2rv(a, af, ag, chi, psi, meanlon, fr, r, v);
  return _rv_pair(r, v);
}

static std::vector< std::vector<double> > kepler(double ro[3], double vo[3], double dtseco) {
  double r[3], v[3];
  AstroLib::kepler(ro, vo, dtseco, r, v);
  return _rv_pair(r, v);
}

static std::vector< std::vector<double> > rv2pqw(double r[3], double v[3]) {
  double rp[3], vp[3];
  AstroLib::rv2pqw(r, v, rp, vp);
  return _rv_pair(rp, vp);
}

static std::vector< std::vector<double> > rv2rsw(double r[3], double v[3]) {
  double rs[3], vs[3];
  std::vector< std::vector<double> > transmat(3, std::vector<double>(3, 0.0));
  AstroLib::rv2rsw(r, v, rs, vs, transmat);
  std::vector< std::vector<double> > out = _rv_pair(rs, vs);
  for (size_t i = 0; i < transmat.size(); ++i) out.push_back(transmat[i]);
  return out;
}

static std::vector< std::vector<double> > rv2ntw(double r[3], double v[3]) {
  double rn[3], vn[3];
  std::vector< std::vector<double> > transmat(3, std::vector<double>(3, 0.0));
  AstroLib::rv2ntw(r, v, rn, vn, transmat);
  std::vector< std::vector<double> > out = _rv_pair(rn, vn);
  for (size_t i = 0; i < transmat.size(); ++i) out.push_back(transmat[i]);
  return out;
}

static void rv2coe(double r[3], double v[3],
                   double& p, double& a, double& ecc, double& incl,
                   double& raan, double& argp, double& nu, double& m,
                   double& eccanom, double& arglat, double& truelon,
                   double& lonper) {
  AstroLib::rv2coe(r, v, p, a, ecc, incl, raan, argp, nu, m,
                   eccanom, arglat, truelon, lonper);
}

static void rv2eq(double r[3], double v[3],
                  double& a, double& n, double& af, double& ag,
                  double& chi, double& psi, double& meanlonM,
                  double& meanlonNu, int& fr) {
  AstroLib::rv2eq(r, v, a, n, af, ag, chi, psi, meanlonM, meanlonNu, fr);
}
%}

%constant double MU = 398600.4415;
%constant double MUM = 3.986004415e14;
%constant double RE = 6378.1363;
%constant double VELKMPS = 7.905366149846074;
%constant double EARTHROT = 7.292115e-05;
%constant double SPEEDOFLIGHT = 2.99792458e8;
