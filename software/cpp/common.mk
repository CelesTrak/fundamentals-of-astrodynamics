CXXSTD ?= c++17
BUILD ?= release

ifeq ($(BUILD),debug)
  OPT ?= -g -O0
else
  OPT ?= -O2
endif

CXXFLAGS ?= -std=$(CXXSTD) $(OPT) $(WARN)

# ---- derived ---------------------------------------------------------------
BUILDDIR ?= build
OBJS     := $(SRCS:%.cpp=$(BUILDDIR)/%.o)
DEPS     := $(OBJS:.o=.d)
TARGET   := lib$(LIBNAME).a

# ---- rules -----------------------------------------------------------------
.PHONY: all clean
all: $(TARGET)

$(TARGET): $(OBJS)
	$(AR) rcs $@ $^
	@echo "built $@"

$(BUILDDIR)/%.o: %.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

clean:
	$(RM) $(OBJS) $(DEPS) $(TARGET)

-include $(DEPS)
