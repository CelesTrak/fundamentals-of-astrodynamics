PYTHON ?= python3
SWIG ?= swig
CXXSTD ?= c++17
PYINC := $(shell $(PYTHON) -c "import sysconfig; print(sysconfig.get_path('include'))")
EXT := $(shell $(PYTHON) -c "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'))")
MODULES := vallado_sgp4 mathtimelib astrolib msis dtm
LIB_DIRS := ../../SGP4/SGP4 ../../mathtimelib/MathTimeLib ../../astrolib/AstroLib \
         ../../eopspw/EopSpw ../../MSIS_Vers/MSIS_Vers ../../DTM_12/DTM_12
vpath %.cpp $(LIB_DIRS)
INCLUDES := $(addprefix -I,$(LIB_DIRS))
FLAGS := -std=$(CXXSTD) -O2 -fPIC $(INCLUDES) $(CPPFLAGS) $(CXXFLAGS)
OBJECTS := $(addprefix build/,$(addsuffix .o,$(notdir $(LIB_DIRS))))
TARGETS := $(addprefix build/_,$(addsuffix $(EXT),$(MODULES)))
PROXIES := $(addprefix build/,$(addsuffix .py,$(MODULES)))

.PHONY: all test clean
all: $(TARGETS) $(PROXIES)

build:
	mkdir -p $@

build/%.o: %.cpp Makefile | build
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@

build/MSIS_Vers.o: FLAGS += -fno-strict-aliasing

build/%_wrap.cxx build/%.py &: %.i Makefile $(foreach dir,$(LIB_DIRS),$(dir)/$(notdir $(dir)).h) | build
	$(SWIG) -c++ -python $(INCLUDES) -outdir build -o build/$*_wrap.cxx $<

build/_vallado_sgp4$(EXT): build/SGP4.o
build/_mathtimelib$(EXT): build/MathTimeLib.o
build/_astrolib$(EXT): build/AstroLib.o build/MathTimeLib.o build/EopSpw.o
build/_msis$(EXT): build/MSIS_Vers.o
build/_dtm$(EXT): build/DTM_12.o

build/_%$(EXT): build/%_wrap.cxx
	$(CXX) $(FLAGS) -I$(PYINC) -shared $^ $(LDFLAGS) -o $@

test: all
	PYTHONPATH=build $(PYTHON) -m pytest -q tests

clean:
	$(RM) $(TARGETS) $(PROXIES) $(OBJECTS) $(OBJECTS:.o=.d) $(addprefix build/,$(addsuffix _wrap.cxx,$(MODULES)))

-include $(OBJECTS:.o=.d)
