%module ValladoSgp4

%{
#include <cstring>
#include "SGP4.h"
%}

%include "../common_ruby.i"

%apply double RUBY_VEC3_OUT[3] { double r_out[3], double v_out[3], double outvec[3] };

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
  int &year, int &mon, int &day, int &hr, int &minute
};

%ignore SGP4Funcs::sgp4;
%apply int &OUTPUT { int &satnum };

%include "SGP4.h"

%inline %{
static bool sgp4(elsetrec& satrec, double tsince,
                 double r_out[3], double v_out[3]) {
  for (int i = 0; i < 3; ++i) r_out[i] = v_out[i] = 0.0;
  return SGP4Funcs::sgp4(satrec, tsince, r_out, v_out);
}
%}
