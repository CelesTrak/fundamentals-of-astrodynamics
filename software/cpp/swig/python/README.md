# Python bindings for the C++ libraries

These optional SWIG extensions call the C++ libraries directly. The
repository's Python package in `software/python` is independent of this build.

## Build and test on Linux

Use GNU Make 4.3 or newer, a C++17 compiler, SWIG 4 and a Python 3
interpreter with development headers. The tests also require pytest.
Run these commands from the repository root.

```tcsh
cd software/cpp/swig/python
make -j4
make test
env PYTHONPATH=build python3 -c 'import mathtimelib as m; print(m.mag([3, 4, 0]))'
```

The example prints `5.0`. Set `PYTHON` on the make command line to
select a specific interpreter, for example `make test PYTHON=python3.13`.
Use that same interpreter to import the modules. Run `make clean` before
changing the Python version or compiler.

## Modules

| Import | Main operations |
| --- | --- |
| `vallado_sgp4` | Parse two-line elements and propagate TEME states |
| `mathtimelib` | Vector and matrix arithmetic, time conversions |
| `astrolib` | Convert states and orbital elements, rotate vectors and solve Kepler's equation |
| `msis` | Evaluate NRLMSISE-00 atmospheric densities and temperatures |
| `dtm` | Evaluate DTM-2012 density and temperature from model files |

Use three-component sequences for vector inputs. See the tests for the
argument order, units and return values of each module. The wrappers expose
selected functions. Routines that require preloaded IAU coefficient tables
are outside the AstroLib binding.

## Propagate a satellite

The first verification case in `datalib/SGP4-VER.TLE` uses WGS-72 and AFSPC
mode. Pass only the 69 TLE columns to catalog mode. The propagation time
is in minutes from epoch, position in km and velocity in km/s.

```python
import vallado_sgp4 as sgp4

line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
line2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"
record = sgp4.elsetrec()
sgp4.twoline2rv(line1, line2, "c", "m", "a", sgp4.wgs72, record)
if record.error:
    raise ValueError(record.error)
ok, position, velocity = sgp4.sgp4(record, 0.0)
if not ok or record.error:
    raise RuntimeError(record.error)
print(position, velocity)
```

Use trusted, correctly formatted TLEs and model files. The native routines
assume valid input. The DTM reader requires paths of at most 99 bytes.
Its tests use the repository's coefficient file and synthetic uncertainty
grids. They exercise density and temperature, and do not validate uncertainty.
