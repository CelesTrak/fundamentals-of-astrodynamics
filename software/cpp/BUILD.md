# Building the C++ libraries on Linux

Run GNU Make from `software/cpp` with a C++17 compiler and an archiver.
The build uses the sources in the Visual Studio projects. The sample
executables have their own project files and are outside this build.

## Quick start

```tcsh
make              # build every library (lib<Name>.a in each library dir)
make -j4          # parallel build
make test         # check calendar lookups, nutation and gravity data
make list         # list the produced archives
make clean        # remove all build artifacts
make CXX=clang++  # use a different compiler
make BUILD=debug  # -g -O0 instead of -O2
make WARN="-Wall -Wextra"   # turn warnings on
```

To build AstroLib on its own, run the following command.

```tcsh
make -C astrolib/AstroLib
```

## Layout

| Library      | Directory                  | Archive            | Depends on (headers)              |
|--------------|----------------------------|--------------------|-----------------------------------|
| MathTimeLib  | `mathtimelib/MathTimeLib`  | `libMathTimeLib.a` | –                                 |
| EopSpw       | `eopspw/EopSpw`            | `libEopSpw.a`      | MathTimeLib                       |
| AstroLib     | `astrolib/AstroLib`        | `libAstroLib.a`    | MathTimeLib, EopSpw               |
| SGP4         | `SGP4/SGP4`                | `libSGP4.a`        | –                                 |
| SGP4DC       | `SGP4DC`            | `libSGP4DC.a`      | MathTimeLib, AstroLib, EopSpw, SGP4 |
| astPert      | `astPert/astPert`         | `libastPert.a`     | MathTimeLib, AstroLib, EopSpw, SGP4, SGP4DC |
| DTM_12       | `DTM_12/DTM_12`           | `libDTM_12.a`      | –                                 |
| MSIS_Vers    | `MSIS_Vers/MSIS_Vers`     | `libMSIS_Vers.a`   | –                                 |

Link the archives used by your program in dependency order, with the
dependent archive first. The `test` recipe shows an example. Run
`make clean` before switching compilers or build flags.

## Language bindings

The [Ruby extensions](swig/ruby/README.md) and [Elixir library](elixir/README.md)
compile position-independent objects from these same sources. Each has its
own build and test commands. Neither requires a prior static library build.
