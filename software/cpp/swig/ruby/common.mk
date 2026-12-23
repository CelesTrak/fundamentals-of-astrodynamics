RUBY ?= ruby
SWIG ?= swig
CXX ?= g++
CXXSTD ?= c++17

RUBYHDR     := $(shell $(RUBY) -rrbconfig -e 'print RbConfig::CONFIG["rubyhdrdir"]')
RUBYARCHHDR := $(shell $(RUBY) -rrbconfig -e 'print RbConfig::CONFIG["rubyarchhdrdir"]')
RUBY_EXT    := $(shell $(RUBY) -rrbconfig -e 'print RbConfig::CONFIG["DLEXT"]')

VPATH := $(addprefix ../../../,$(LIB_DIRS))
INCLUDES := $(addprefix -I,$(VPATH))
VALLADO_OBJ := $(addsuffix .o,$(notdir $(LIB_DIRS)))
HEADERS := $(foreach d,$(VPATH),$(d)/$(notdir $(d)).h)
REQ_CXXFLAGS := -std=$(CXXSTD) -O2 -fPIC $(INCLUDES)
WRAP := $(MODULE)_wrap.cxx
TARGET := $(RUBY_MODULE).$(RUBY_EXT)

.PHONY: all test clean
all: $(TARGET)

$(WRAP): $(MODULE).i ../common_ruby.i $(HEADERS)
	$(SWIG) -c++ -ruby -I.. $(INCLUDES) -o $@ $<

%.o: %.cpp $(HEADERS)
	$(CXX) $(REQ_CXXFLAGS) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(TARGET): $(WRAP) $(VALLADO_OBJ)
	$(CXX) $(REQ_CXXFLAGS) $(CPPFLAGS) $(CXXFLAGS) -I$(RUBYHDR) -I$(RUBYARCHHDR) -shared $^ $(LDFLAGS) -o $@

test: all
	$(RUBY) test_$(patsubst %_ruby,%,$(MODULE)).rb

clean:
	$(RM) $(WRAP) $(TARGET) $(VALLADO_OBJ)
