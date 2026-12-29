# Changelog

## [Unreleased]
- Covariance conversion fixes ([Issue #57](https://github.com/CelesTrak/fundamentals-of-astrodynamics/issues/57)):
  - Equinoctial covariances using true longitude (`TRUE_A`, `TRUE_N`), mean motion (`MEAN_N`), or a retrograde factor of -1 are now converted correctly in both directions
  - `covct2eq` now takes `anom_type` (an `AnomalyType`) in place of `use_mean_anom`, matching `coveq2ct`
  - Lat/lon flight-parameter covariances are now converted correctly in both directions
- SGP4 now stops at the first propagation error and returns NaN for position and velocity (decayed satellites still return both); `PropagationError.ORBITAL_DECAY` is now 6 (was 5)

## [0.5.0] - 2026-12-13
- SGP4 bugfixes:
  - Deep-space objects (period of 225 minutes or more) now propagate correctly; previously their positions were wrong, and non-resonant orbits raised an error
  - Negative BSTAR and second-derivative-of-mean-motion values are now read with their sign
  - TLE epochs from 1957-1999 are no longer placed in 1900
- SGP4 now rejects TLEs whose ephemeris type is not 0, such as SGP4-XP element sets ([Issue #183](https://github.com/CelesTrak/fundamentals-of-astrodynamics/issues/183))
- SGP4 now handles Alpha-5 satellite numbers (previously these raised an error)
- `coe2rv` and `rv2coe` accept an optional gravitational parameter `mu`, for use with any celestial body ([Issue #158](https://github.com/CelesTrak/fundamentals-of-astrodynamics/issues/158))
- Small fix in the initial guess for moon rise/set times
- Support for NumPy 2.x and Python 3.11-3.13; dependency version pins relaxed

## [0.4.1] - 2025-09-22
- Minor update in sun ecliptic parameters

## [0.4.0] - 2025-07-21
- Bugfix in `convtime` routine
- Added quaternion / rotation transformation functions

## [0.3.0] - 2025-07-02
- Bugfix ([Issue #127](https://github.com/CelesTrak/fundamentals-of-astrodynamics/issues/127)) + updates for Lambert minimum time function
- Minor updates to time data function signatures
- Added GPS time output to `convtime` routine
- Added gravity acceleration functions (Gottlieb, Lear, GTDS, Montenbruck, and Pines)

## [0.2.0] - 2025-03-10
- Updated functions to match current MATLAB routines:
  - IOD angles (`laplace` and `gauss`)
  - Minor name refactoring in IAU functions
  - Add `rv2sez` and `sez2rv` frame conversions, and refactor other function names
  - Add Lambert function `tmax_rp` (`lamberttmaxrp` in MATLAB) and update `battin` function
  - Add `checkhitearthc` (canonical version of `checkhitearth`)
  - Update gravity functions
  - Bugfix for `rv2coe` ([Issue #125](https://github.com/CelesTrak/fundamentals-of-astrodynamics/issues/125))

## [0.1.1] - 2025-02-09
- Added separate description for PyPI.

## [0.1.0] - 2025-02-01
- Initial release
