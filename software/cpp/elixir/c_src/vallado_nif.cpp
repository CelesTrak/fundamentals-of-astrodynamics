#include <fine.hpp>
#include "SGP4.h"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#include "AstroLib.h"
#pragma GCC diagnostic pop
#undef pi
#undef re
#undef mu
#include <algorithm>
#include <array>
#include <cmath>
#include <regex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <variant>
#include <vector>

// Immutable after publication. SGP4 mutates a local copy on every call, including
// its deep-space integrator state. Sharing a BEAM reference needs no mutex.
struct Satellite { elsetrec record{}; };
FINE_RESOURCE(Satellite);
using Resource = fine::ResourcePtr<Satellite>;
using Vec = std::tuple<double, double, double>;
using State = std::variant<fine::Ok<Vec, Vec>, fine::Error<int64_t>>;
using Parsed = std::variant<fine::Ok<Resource>, fine::Error<int64_t>>;
constexpr double pi = 3.14159265358979323846;
constexpr double max_minutes = 5256000.0; // Work bound, NOT an accuracy guarantee.
constexpr unsigned max_batch = 1024;

void require(bool condition, const char *message) {
  if (!condition) throw std::invalid_argument(message);
}
void require_finite(double x) { require(std::isfinite(x), "expected finite number"); }
gravconsttype gravity(int64_t model) {
  require(model >= 0 && model <= 2, "gravity must be 0, 1, or 2");
  return static_cast<gravconsttype>(model);
}
std::array<double, 3> vector(Vec v) {
  auto [x, y, z] = v;
  require_finite(x); require_finite(y); require_finite(z);
  // Avoid overflow in upstream sums of squares and cross products.
  require(std::max({std::abs(x), std::abs(y), std::abs(z)}) <= 1e30,
          "vector component exceeds supported magnitude");
  return {x, y, z};
}
Vec tuple(const double *v) { return {v[0], v[1], v[2]}; }
bool leap(int year) { return year % 4 == 0 && (year % 100 != 0 || year % 400 == 0); }
void year_ok(int64_t year) {
  require(year >= 1901 && year <= 2099, "calendar helpers support years 1901..2099");
}
double field(const std::string &s, size_t start, size_t length) {
  auto value = s.substr(start, length);
  size_t end = 0;
  double n = std::stod(value, &end);
  require(value.find_first_not_of(' ', end) == std::string::npos, "invalid numeric TLE field");
  require_finite(n);
  return n;
}
bool checksum(const std::string &line) {
  int sum = 0;
  for (size_t i = 0; i < 68; ++i) {
    char c = line[i];
    if (c >= '0' && c <= '9') sum += c - '0';
    else if (c == '-') ++sum;
  }
  return sum % 10 == line[68] - '0';
}
void validate_tle(const std::string &l1, const std::string &l2, bool check) {
  require(l1.size() == 69 && l2.size() == 69, "TLE lines must be exactly 69 ASCII bytes");
  // Validate BEFORE calling Vallado's legacy sscanf parser: it does not check
  // conversion counts and otherwise can use uninitialized exponent variables.
  static const std::regex line1(
    R"(^1 ([0-9A-HJ-NP-Z][0-9]{4})[A-Z ] [A-Z0-9 ]{8} [0-9]{2}[0-9]{3}\.[0-9]{8} [ +\-]\.[0-9]{8} [ +\-][0-9]{5}[+\-][0-9] [ +\-][0-9]{5}[+\-][0-9] [0-9 ] [ 0-9]{4}[0-9]$)");
  static const std::regex line2(
    R"(^2 ([0-9A-HJ-NP-Z][0-9]{4}) [ 0-9]{3}\.[0-9]{4} [ 0-9]{3}\.[0-9]{4} [0-9]{7} [ 0-9]{3}\.[0-9]{4} [ 0-9]{3}\.[0-9]{4} [ 0-9]{2}\.[0-9]{8}[ 0-9]{5}[0-9]$)");
  require(std::regex_match(l1, line1) && std::regex_match(l2, line2), "invalid fixed-column TLE format");
  require(l1.substr(2, 5) == l2.substr(2, 5), "TLE satellite identifiers do not match");
  if (check) require(checksum(l1) && checksum(l2), "invalid TLE checksum");
  // Validate every numeric field that may contain spaces, not just its alphabet.
  field(l1, 64, 4); field(l2, 63, 5);
  int y = static_cast<int>(field(l1, 18, 2));
  y += y < 57 ? 2000 : 1900;
  double day = field(l1, 20, 12);
  require(day >= 1 && day < (leap(y) ? 367 : 366), "invalid TLE epoch day");
  double inc = field(l2, 8, 8);
  require(inc >= 0 && inc <= 180, "inclination must be in 0..180 degrees");
  for (size_t offset : {17, 34, 43}) {
    double angle = field(l2, offset, 8);
    require(angle >= 0 && angle < 360, "TLE angle must be in [0,360) degrees");
  }
  require(field(l2, 52, 11) > 0, "mean motion must be positive");
}

Parsed parse_tle(ErlNifEnv *, std::string l1, std::string l2,
                 int64_t model, std::string mode, bool check) {
  auto grav = gravity(model);
  require(mode == "a" || mode == "i", "operation mode must be a or i");
  validate_tle(l1, l2, check);
  char first[130] = {}, second[130] = {};
  std::copy(l1.begin(), l1.end(), first);
  std::copy(l2.begin(), l2.end(), second);
  auto sat = fine::make_resource<Satellite>();
  double start = 0, stop = 0, step = 0;
  // Catalog mode never reads stdin. Caller controls propagation times separately.
  SGP4Funcs::twoline2rv(first, second, 'c', 'm', mode[0], grav, start, stop, step, sat->record);
  if (sat->record.error != 0) return fine::Error(int64_t(sat->record.error));
  require(std::isfinite(sat->record.no_unkozai) && sat->record.no_unkozai > 0,
          "initialization produced invalid mean motion");
  return fine::Ok(sat);
}
FINE_NIF(parse_tle, ERL_NIF_DIRTY_JOB_CPU_BOUND);

// GP elements use the same SGP4 mean elements as TLE, without TLE rounding.
// Identifier is held by the caller; the legacy record only has a 6-byte field.
Parsed init_gp(ErlNifEnv *, double jd, double fraction, double e, double inc,
               double node, double argp, double mean, double motion, double bstar) {
  for (double x : {jd, fraction, e, inc, node, argp, mean, motion, bstar}) require_finite(x);
  require(jd >= 2415385.5 && jd + fraction < 2488069.5 && fraction >= 0 && fraction < 1,
          "GP epoch must be in 1901..2099");
  require(e >= 0 && e < 1 && inc >= 0 && inc <= pi && motion > 0 && motion < 1,
          "invalid GP eccentricity, inclination or mean motion");
  for (double a : {node, argp, mean}) require(a >= 0 && a < 2*pi, "GP angles must be in [0,2*pi)");
  require(std::abs(bstar) <= 10, "BSTAR exceeds supported range");
  auto sat = fine::make_resource<Satellite>();
  SGP4Funcs::sgp4init(wgs72, 'a', "00000", (jd - 2433281.5) + fraction,
                    bstar, 0, 0, e, argp, inc, mean, motion, node, sat->record);
  sat->record.jdsatepoch = jd;
  sat->record.jdsatepochF = fraction;
  if (sat->record.error != 0) return fine::Error(int64_t(sat->record.error));
  return fine::Ok(sat);
}
FINE_NIF(init_gp, ERL_NIF_DIRTY_JOB_CPU_BOUND);

auto teme_ecef(ErlNifEnv *, Vec position, Vec velocity,
               std::tuple<double, double, double, double, double> eop) {
  auto r = vector(position), v = vector(velocity);
  auto [ttt, jdut1, lod, xp, yp] = eop;
  for (double x : {ttt, jdut1, lod, xp, yp}) require_finite(x);
  require(std::abs(ttt) <= 2 && jdut1 >= 2415385.5 && jdut1 < 2488069.5 &&
          std::abs(lod) <= 1 && std::abs(xp) <= 0.001 && std::abs(yp) <= 0.001,
          "frame epoch or EOP outside supported range");
  double a[3] = {}, re[3] = {}, ve[3] = {}, ae[3] = {};
  AstroLib::teme_ecef(r.data(), v.data(), a, MathTimeLib::eTo, re, ve, ae,
                      ttt, jdut1, lod, xp, yp, 2);
  return std::make_tuple(tuple(re), tuple(ve));
}
FINE_NIF(teme_ecef, 0);

State state_at(const Resource &sat, double minutes) {
  require_finite(minutes);
  require(std::abs(minutes) <= max_minutes, "tsince exceeds +/-5256000 minute work limit");
  elsetrec local = sat->record;
  double r[3] = {}, v[3] = {};
  bool ok = SGP4Funcs::sgp4(local, minutes, r, v);
  if (!ok || local.error != 0) return fine::Error(int64_t(local.error));
  for (int i = 0; i < 3; ++i) {
    // Code -1 belongs to this wrapper; positive codes belong to Vallado.
    if (!std::isfinite(r[i]) || !std::isfinite(v[i])) return fine::Error(int64_t(-1));
  }
  return fine::Ok(tuple(r), tuple(v));
}
State propagate(ErlNifEnv *, Resource sat, double minutes) { return state_at(sat, minutes); }
FINE_NIF(propagate, ERL_NIF_DIRTY_JOB_CPU_BOUND);

std::vector<State> propagate_many(ErlNifEnv *env, Resource sat, fine::Term times) {
  unsigned length;
  require(enif_get_list_length(env, times, &length) && length <= max_batch,
          "expected a proper list of at most 1024 times");
  auto minutes = fine::decode<std::vector<double>>(env, times);
  std::vector<State> states;
  states.reserve(length);
  for (double t : minutes) states.push_back(state_at(sat, t));
  return states;
}
FINE_NIF(propagate_many, ERL_NIF_DIRTY_JOB_CPU_BOUND);

auto info(ErlNifEnv *, Resource sat) {
  const auto &r = sat->record;
  return std::make_tuple(std::string(r.satnumStr), int64_t(r.error), r.jdsatepoch,
    r.jdsatepochF, r.ecco, r.inclo, r.nodeo, r.argpo, r.mo, r.no_kozai,
    r.bstar, std::string(1, r.method), std::string(1, r.operationmode));
}
FINE_NIF(info, 0);
std::string version(ErlNifEnv *) { return SGP4Version; }
FINE_NIF(version, 0);
auto getgravconst(ErlNifEnv *, int64_t model) {
  double t, mu, re, xke, j2, j3, j4, ratio;
  SGP4Funcs::getgravconst(gravity(model), t, mu, re, xke, j2, j3, j4, ratio);
  return std::make_tuple(t, mu, re, xke, j2, j3, j4, ratio);
}
FINE_NIF(getgravconst, 0);
auto jday(ErlNifEnv *, int64_t y, int64_t m, int64_t d, int64_t h, int64_t min, double s) {
  year_ok(y); require_finite(s);
  require(m >= 1 && m <= 12, "month must be in 1..12");
  int days[] = {31, leap(y) ? 29 : 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  require(d >= 1 && d <= days[m-1] && h >= 0 && h < 24 && min >= 0 && min < 60 && s >= 0 && s < 60,
          "invalid calendar date or time (leap seconds are not supported)");
  double jd, frac;
  SGP4Funcs::jday_SGP4(y, m, d, h, min, s, jd, frac);
  return std::make_tuple(jd, frac);
}
FINE_NIF(jday, 0);
auto invjday(ErlNifEnv *, double jd, double frac) {
  require_finite(jd); require_finite(frac);
  require(jd >= 2415385.5 && jd < 2488069.5 && frac >= 0 && frac < 1 && jd + frac < 2488069.5,
          "expected Julian date in 1901..2099 with fraction in [0,1)");
  int y, m, d, h, min; double s;
  SGP4Funcs::invjday_SGP4(jd, frac, y, m, d, h, min, s);
  return std::make_tuple(int64_t(y), int64_t(m), int64_t(d), int64_t(h), int64_t(min), s);
}
FINE_NIF(invjday, 0);
auto days2mdhms(ErlNifEnv *, int64_t y, double day) {
  year_ok(y); require_finite(day);
  require(day >= 1 && day < (leap(y) ? 367 : 366), "day of year out of range");
  int m, d, h, min; double s;
  SGP4Funcs::days2mdhms_SGP4(y, day, m, d, h, min, s);
  return std::make_tuple(int64_t(m), int64_t(d), int64_t(h), int64_t(min), s);
}
FINE_NIF(days2mdhms, 0);
double gstime(ErlNifEnv *, double jd) {
  require_finite(jd); require(jd >= 2415385.5 && jd < 2488069.5, "JD must be in 1901..2099");
  return SGP4Funcs::gstime_SGP4(jd);
}
FINE_NIF(gstime, 0);
double mag(ErlNifEnv *, Vec input) { auto v = vector(input); return SGP4Funcs::mag_SGP4(v.data()); }
FINE_NIF(mag, 0);
double dot(ErlNifEnv *, Vec a, Vec b) {
  auto x = vector(a), y = vector(b); return SGP4Funcs::dot_SGP4(x.data(), y.data());
}
FINE_NIF(dot, 0);
Vec cross(ErlNifEnv *, Vec a, Vec b) {
  auto x = vector(a), y = vector(b); double out[3];
  SGP4Funcs::cross_SGP4(x.data(), y.data(), out); return tuple(out);
}
FINE_NIF(cross, 0);
double angle(ErlNifEnv *, Vec a, Vec b) {
  auto x = vector(a), y = vector(b);
  require(SGP4Funcs::mag_SGP4(x.data()) * SGP4Funcs::mag_SGP4(y.data()) > 1e-16,
          "angle requires nonzero vectors");
  return SGP4Funcs::angle_SGP4(x.data(), y.data());
}
FINE_NIF(angle, 0);
auto rv2coe(ErlNifEnv *, Vec r, Vec v, double mu) {
  auto x = vector(r), y = vector(v); require_finite(mu);
  require(mu > 0 && mu <= 1e20, "mu must be positive and <= 1e20");
  require(SGP4Funcs::mag_SGP4(x.data()) > 1e-8, "position must be nonzero");
  double h[3]; SGP4Funcs::cross_SGP4(x.data(), y.data(), h);
  require(SGP4Funcs::mag_SGP4(h) > 1e-8, "state must have nonzero angular momentum");
  double p, a, e, i, node, argp, nu, m, u, lon, peri;
  SGP4Funcs::rv2coe_SGP4(x.data(), y.data(), mu, p, a, e, i, node, argp, nu, m, u, lon, peri);
  for (double value : {p, a, e, i, node, argp, nu, m, u, lon, peri}) require_finite(value);
  return std::make_tuple(p, a, e, i, node, argp, nu, m, u, lon, peri);
}
FINE_NIF(rv2coe, 0);
auto newtonnu(ErlNifEnv *, double e, double nu) {
  require_finite(e); require_finite(nu);
  require(e >= 0 && e < 1 && std::abs(nu) <= 2*pi, "newtonnu supports elliptic e in [0,1) and |nu| <= 2*pi");
  double anomaly, mean;
  SGP4Funcs::newtonnu_SGP4(e, nu, anomaly, mean);
  return std::make_tuple(anomaly, mean);
}
FINE_NIF(newtonnu, 0);
double sgn(ErlNifEnv *, double x) { require_finite(x); return SGP4Funcs::sgn_SGP4(x); }
FINE_NIF(sgn, 0);

FINE_INIT("Elixir.Vallado.Native");
