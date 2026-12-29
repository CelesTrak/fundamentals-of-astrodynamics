# Top-level Makefile for the Vallado / CelesTrak C++ libraries.
#
# Builds a static archive (lib<NAME>.a) for every library by recursing into its
# directory. Each library also has its own Makefile and can be built on its own.
#
#   make            build all libraries
#   make <name>     build one library directory (e.g. make astrolib/AstroLib)
#   make clean      remove all build artifacts
#   make test       run the C++ regression tests
#   make list       show the produced archives
#
# Override the toolchain/flags as usual, e.g.:
#   make CXX=clang++ BUILD=debug
#   make WARN="-Wall -Wextra"
#
# Library directories (each holds <Name>/<Name>/Makefile). Order is the
# dependency order, low-level first.
MATHTIMELIB := mathtimelib/MathTimeLib
EOPSPW      := eopspw/EopSpw
ASTROLIB    := astrolib/AstroLib
SGP4        := SGP4/SGP4
SGP4DC      := SGP4DC
ASTPERT     := astPert/astPert
DTM_12      := DTM_12/DTM_12
MSIS_VERS   := MSIS_Vers/MSIS_Vers

LIB_DIRS := $(MATHTIMELIB) $(EOPSPW) $(ASTROLIB) $(SGP4) $(SGP4DC) \
            $(ASTPERT) $(DTM_12) $(MSIS_VERS)

.PHONY: all clean list test $(LIB_DIRS)

all: $(LIB_DIRS)

# Build each library by recursing into its directory.
$(LIB_DIRS):
	$(MAKE) -C $@

# Inter-library dependencies (headers). They also keep `make -j` correct.
$(EOPSPW):   $(MATHTIMELIB)
$(ASTROLIB): $(MATHTIMELIB) $(EOPSPW)
$(SGP4DC):   $(MATHTIMELIB) $(ASTROLIB) $(EOPSPW) $(SGP4)
$(ASTPERT):  $(MATHTIMELIB) $(ASTROLIB) $(EOPSPW) $(SGP4) $(SGP4DC)

test: all
	@mkdir -p build
	$(CXX) -std=c++17 $(CPPFLAGS) $(CXXFLAGS) tests/portability.cpp \
	    $(ASTPERT)/libastPert.a $(SGP4DC)/libSGP4DC.a $(ASTROLIB)/libAstroLib.a \
	    $(EOPSPW)/libEopSpw.a $(MATHTIMELIB)/libMathTimeLib.a $(SGP4)/libSGP4.a \
	    $(LDFLAGS) -o build/portability
	./build/portability

clean:
	$(RM) build/portability
	@for d in $(LIB_DIRS); do $(MAKE) -C $$d clean; done

list:
	@echo "Library archives:"
	@for d in $(LIB_DIRS); do \
	  for a in $$d/lib*.a; do \
	    [ -f "$$a" ] && echo "  $$a" || true; \
	  done; \
	done
