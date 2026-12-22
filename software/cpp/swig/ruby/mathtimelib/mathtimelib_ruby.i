%module ValladoMathTimeLib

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

%include "../common_ruby.i"

%apply double RUBY_VEC3_OUT[3] {
  double outvec[3], double vecout[3]
};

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

%ignore MathTimeLib::writevec;
%ignore MathTimeLib::writemat;
%ignore MathTimeLib::writeexpmat;
%ignore MathTimeLib::getIntMonth;
%ignore MathTimeLib::getIntDay;
%ignore MathTimeLib::hms_sec;
%ignore MathTimeLib::hms_ut;
%ignore MathTimeLib::hms_rad;
%ignore MathTimeLib::dms_rad;
%ignore MathTimeLib::addvec;
%ignore MathTimeLib::addvec3;
%ignore MathTimeLib::Percentile;
%ignore MathTimeLib::rot1mat;
%ignore MathTimeLib::rot2mat;
%ignore MathTimeLib::rot3mat;
%ignore MathTimeLib::determinant;
%ignore MathTimeLib::matinverse;
%ignore MathTimeLib::matmult;
%ignore MathTimeLib::vecouter;
%ignore MathTimeLib::matequal;
%ignore MathTimeLib::matscale;
%ignore MathTimeLib::matadd;
%ignore MathTimeLib::matsub;
%ignore MathTimeLib::mattrans;
%ignore MathTimeLib::cholesky;
%ignore MathTimeLib::ludecomp;
%ignore MathTimeLib::lubksub;

%include "MathTimeLib.h"

%inline %{
static void addvec(double a1, double vec1[3], double a2, double vec2[3],
                   double outvec[3]) {
  MathTimeLib::addvec(a1, vec1, a2, vec2, outvec);
}

static void addvec3(double a1, double vec1[3], double a2, double vec2[3],
                    double a3, double vec3[3], double outvec[3]) {
  MathTimeLib::addvec3(a1, vec1, a2, vec2, a3, vec3, outvec);
}

static std::vector< std::vector<double> > rot1mat(double xval) {
  std::vector< std::vector<double> > m; MathTimeLib::rot1mat(xval, m); return m;
}

static std::vector< std::vector<double> > rot2mat(double xval) {
  std::vector< std::vector<double> > m; MathTimeLib::rot2mat(xval, m); return m;
}

static std::vector< std::vector<double> > rot3mat(double xval) {
  std::vector< std::vector<double> > m; MathTimeLib::rot3mat(xval, m); return m;
}

static double determinant(std::vector< std::vector<double> > mat, int order) {
  check_shape(mat, order, order);
  return MathTimeLib::determinant(mat, order);
}

static std::vector< std::vector<double> >
matinverse(std::vector< std::vector<double> > mat, int order) {
  check_shape(mat, order, order);
  std::vector< std::vector<double> > inv; MathTimeLib::matinverse(mat, order, inv); return inv;
}

static std::vector< std::vector<double> >
mattrans(std::vector< std::vector<double> > mat1, int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  std::vector< std::vector<double> > mat2; MathTimeLib::mattrans(mat1, mat2, mat1r, mat1c); return mat2;
}

static std::vector< std::vector<double> >
matmult(std::vector< std::vector<double> > mat1,
        std::vector< std::vector<double> > mat2,
        int mat1r, int mat1c, int mat2c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1c, mat2c);
  std::vector< std::vector<double> > mat3; MathTimeLib::matmult(mat1, mat2, mat3, mat1r, mat1c, mat2c); return mat3;
}

static std::vector< std::vector<double> >
matadd(std::vector< std::vector<double> > mat1,
       std::vector< std::vector<double> > mat2,
       int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1r, mat1c);
  std::vector< std::vector<double> > mat3; MathTimeLib::matadd(mat1, mat2, mat1r, mat1c, mat3); return mat3;
}

static std::vector< std::vector<double> >
matsub(std::vector< std::vector<double> > mat1,
       std::vector< std::vector<double> > mat2,
       int mat1r, int mat1c) {
  check_shape(mat1, mat1r, mat1c);
  check_shape(mat2, mat1r, mat1c);
  std::vector< std::vector<double> > mat3; MathTimeLib::matsub(mat1, mat2, mat1r, mat1c, mat3); return mat3;
}

static std::vector< std::vector<double> >
matscale(std::vector< std::vector<double> > mat1, int matr, int matc, double scale) {
  check_shape(mat1, matr, matc);
  std::vector< std::vector<double> > mat2; MathTimeLib::matscale(mat1, matr, matc, scale, mat2); return mat2;
}

static std::vector< std::vector<double> >
matequal(std::vector< std::vector<double> > mat1, int matr) {
  check_shape(mat1, matr, matr);
  std::vector< std::vector<double> > mat2; MathTimeLib::matequal(mat1, matr, mat2); return mat2;
}

static std::vector< std::vector<double> > vecouter(double vec1[3], double vec2[3]) {
  std::vector< std::vector<double> > m; MathTimeLib::vecouter(vec1, vec2, m); return m;
}

static std::vector< std::vector<double> >
cholesky(std::vector< std::vector<double> > a, int n) {
  check_shape(a, n, n);
  std::vector< std::vector<double> > r; MathTimeLib::cholesky(a, n, r); return r;
}
%}

%constant double PI = 3.14159265358979323846;
%constant double TWOPI = 6.28318530717958647692;
%constant double INFINITE = 999999.9;
%constant double UNDEFINED = 999999.1;
