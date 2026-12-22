# Vallado from Elixir

This Mix library uses Fine to call the C++ implementations of SGP4 and
TEME-to-ECEF conversion in this repository. It also exposes GP initialization,
time, vector and orbital-element helpers.

## Build and test

From the repository root, use Elixir 1.17 or later in the 1.x series,
Erlang/OTP with development headers, a C++17 compiler, GNU Make and Hex.

```tcsh
cd software/cpp/elixir
mix deps.get
mix compile --warnings-as-errors
mix test
mix run examples/quick_start.exs
mix format --check-formatted
```

Keep the repository layout intact. The Makefile compiles the native library
in the Mix build directory. The tests use the repository's `datalib` and
`software/cpp/TestSGP4/TestSGP4` files.

## API and units

```elixir
alias Vallado.SGP4
{:ok, satellite} = SGP4.from_tle(line1, line2,
  gravity: :wgs72, opsmode: :a, checksum: true)
{:ok, r, v} = SGP4.propagate(satellite, 60.0)
results = SGP4.propagate_many(satellite, [0, 60, -60])
metadata = SGP4.info(satellite)
```

TLE lines must be exactly 69 ASCII bytes with matching satellite identifiers,
valid fixed columns and physical ranges, and (by default) valid checksums.
Remove newline characters; explicitly strip verification-file time suffixes.
`checksum: false` skips **only** the checksum for trusted historical fixtures.
Alpha-5 identifiers are accepted. No interactive Vallado run mode is exposed.

* `from_tle/3`: `{:ok, reference}` or `{:error, sgp4_code}`. Initialization calls
  Vallado `twoline2rv` in catalog mode, which calls `sgp4init` internally.
* `propagate/2`: minutes from the TLE epoch, positive or negative;
  `{:ok, {x,y,z}, {vx,vy,vz}}` or `{:error, code}`. TEME, km and km/s.
* `propagate_many/2`: proper list of at most 1024 times; one result per input,
  preserving order. Empty lists are accepted. Chunk larger jobs in Elixir.
* `propagate_at/2`: an ISO-calendar UTC `DateTime`, using split Julian-date
  arithmetic. Not a leap-second, UT1, or Earth-orientation service.
* `info/1`: initialization snapshot including satellite ID, split epoch,
  mean elements in radians/radians per minute, BSTAR, `method` (`"n"` or `"d"`),
  and operation mode. It is not the last propagated state or its last error.
* `gravity_models/0`, `getgravconst/1`, `version/0` expose constants and version.
* `jday/6`, `invjday/2`, `days2mdhms/2`, `gstime/1` wrap time helpers.
  Calendar helpers support 1901..2099; seconds must be in [0,60).
  `gstime/1` expects UT1. `invjday/2` requires fraction in [0,1).
* `mag/1`, `dot/2`, `cross/2`, `angle/2` accept three-element lists or tuples.
  Vector components are limited to absolute magnitude 1e30 to avoid overflow
  in intermediate products, well beyond practical satellite-state values.
* `rv2coe/3`: `{p,a,e,i,raan,argp,nu,m,u,lon,peri}`, lengths km, angles radians,
  gravitational parameter km^3/s^2. Undefined-angle sentinel `999999.1` is
  retained. Osculating elements differ from TLE mean elements.
* `newtonnu/2`: elliptic eccentricity in [0,1), |true anomaly| <= 2*pi;
  `{eccentric_anomaly, mean_anomaly}` in radians.
* `sgn/1`: upstream sign helper, with zero returning +1.0.
* `Vallado.GP.from_elements/1`: complete SGP4 mean elements, epoch UTC DateTime,
  angles in degrees, mean motion rev/day, BSTAR inverse Earth radii. WGS-72/AFSPC.
  Keep catalog identity separately; native legacy record ID is `00000`.
* `Vallado.Frames.teme_to_ecef/4`: TEME position/velocity, UTC DateTime and explicit
  EOP map (`dut1_s`, `tt_minus_utc_s`, `lod_s`, `xp_rad`, `yp_rad`); returns ECEF
  position/velocity in km and km/s, including the Earth-spin velocity correction.
* `Vallado.Frames.approximate/3`: explicitly zero UT1−UTC, polar motion and LOD;
  TT−UTC=69.184s. Screening use only, with a separate uncertainty allowance.
* `Vallado.Frames.geodetic/1`: ECEF km → WGS-84 longitude/latitude degrees and
  ellipsoidal altitude km. Supports the poles without a division singularity.

WGS-72 and AFSPC `:a` mode are the defaults. Improved `:i`
mode and WGS-72-old/WGS-84 are explicit choices. Model selection must be
consistent with the orbital data and comparison reference.

## Errors, resources, and concurrency

Malformed arguments raise `ArgumentError`; Vallado numerical failures return
an error tuple. Positive codes are the upstream SGP4 codes: 1 invalid mean
eccentricity/semi-major-axis conditions, 2 nonpositive mean motion, 3 invalid
perturbed eccentricity, 4 negative semi-latus rectum, 6 decayed orbit, 7 invalid identifier, 9 unsupported ephemeris type. Code 5
is reserved in the upstream documentation. Wrapper code -1 means nonfinite
state output. No state is returned on failure. Do not treat failures as valid
zero vectors or satellite exclusions.

The opaque resource holds an initialized record. Each propagation copies it,
so concurrent calls and out-of-order times cannot race on Vallado's mutable
deep-space integration state. Garbage collection frees the resource. Persist
the original TLE and settings across node restarts.

Parsing and propagation run as dirty CPU NIFs. A native call has a work limit
of +/-5,256,000 minutes and batches are capped at 1024 points. These limits bound CPU work. Accuracy depends on the input data and propagation interval. Use bounded `Task.async_stream/3`
concurrency in background work, and choose smaller chunks for cancellation.
Terminating a caller does not interrupt a dirty NIF already executing. Fine
converts C++ exceptions to Elixir exceptions, but a native memory fault can
still crash BEAM. Dirty schedulers are not process isolation.

SGP4 returns TEME coordinates. Use `Vallado.Frames`
explicitly for conversion and record the EOP assumptions. The wrapper does not
establish the accuracy of a stale TLE or provide sensor access geometry.

## Test coverage

The tests use the published `.e` TEME ephemerides for 00005, 04632, 08195, and 24208 (including
negative times, deep-space and resonance cases). Expected states are not
generated by the wrapper under test. Further tests cover concurrent sharing,
nonmonotonic batches, UTC epochs, decay errors, malformed inputs, date bounds,
gravity models, and the runnable tutorial example. `test/frames_gp_test.exs`
checks GP/TLE equivalence, analytic frame rotation including Earth-spin velocity,
explicit EOP, WGS-84 geodetic round trips, poles and invalid ranges.
