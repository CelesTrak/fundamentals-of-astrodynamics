# Vallado Ruby bindings (SWIG)

The five extensions use the C++ sources in this repository.

- `sgp4/` -> `Vallado::SGP4`
- `mathtimelib/` -> `Vallado::MathTimeLib`
- `astrolib/` -> `Vallado::AstroLib`
- `msis/` -> `Vallado::MSIS`
- `dtm/` -> `Vallado::DTM`

## Build and test

Start in `software/cpp` with SWIG, a C++17 compiler and Ruby development
headers available through `RbConfig`.

```tcsh
cd swig/ruby
make        # build all five Ruby extensions
make test   # run smoke tests for all five
ruby examples/basic_usage.rb
```

Each module directory also supports `make`, `make test`, and `make clean`.

DTM reads the
coefficient file under `datalib` and requires paths of at most 99 bytes.
The example uses synthetic uncertainty grids for the density calculation.
Use trusted, correctly formatted input files with the native readers.

## Usage

```ruby
require_relative "sgp4/vallado_sgp4"
require_relative "mathtimelib/vallado_mathtimelib"
require_relative "astrolib/vallado_astrolib"
require_relative "msis/vallado_msis"
require_relative "dtm/vallado_dtm"

m = Vallado::MathTimeLib
puts m.mag([3.0, 4.0, 0.0])
puts m.cross([1, 0, 0], [0, 1, 0]).inspect

model = Vallado::MSIS.make_model
d, t = Vallado::MSIS.gtd7(model, 172, 29_000.0, 400.0, 60.0, -70.0, 16.0,
                          150.0, 150.0, [4.0] * 7, 48)
puts "rho=#{d[6]} kg/m^3, T=#{t[2]} K"
```

Ruby conventions:

- C++ `double[3]` inputs accept Ruby Arrays of length 3.
- C++ vector/matrix results are returned as ordinary nested Ruby Arrays.
- Mapped C++ reference outputs become multiple Ruby return values.
- Ruby/SWIG corrects C++ names to Ruby constants/classes, for example
  `elsetrec` -> `Vallado::SGP4::Elsetrec` and `wgs72` ->
  `Vallado::SGP4::Wgs72`.
