# elixir_make supplies MIX_APP_PATH and ERTS_INCLUDE_DIR.
CXX ?= c++
ifndef MIX_APP_PATH
$(error Run this Makefile through mix compile, which supplies MIX_APP_PATH)
endif
VPATH := ../SGP4/SGP4 ../astrolib/AstroLib ../mathtimelib/MathTimeLib ../eopspw/EopSpw
BUILD_DIR := $(MIX_APP_PATH)/obj
TARGET := $(MIX_APP_PATH)/priv/vallado_nif.so
OBJECTS := $(BUILD_DIR)/vallado_nif.o $(BUILD_DIR)/SGP4.o $(BUILD_DIR)/AstroLib.o $(BUILD_DIR)/MathTimeLib.o $(BUILD_DIR)/EopSpw.o
REQUIRED_FLAGS := -std=c++17 -O2 -fPIC -fvisibility=hidden
INCLUDES := -I$(FINE_INCLUDE_DIR) -I$(ERTS_INCLUDE_DIR) $(addprefix -I,$(VPATH))
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  SHARED_FLAGS := -shared -undefined dynamic_lookup
else
  SHARED_FLAGS := -shared
endif

.PHONY: all clean
all: $(TARGET)

$(BUILD_DIR)/vallado_nif.o: c_src/vallado_nif.cpp $(FINE_INCLUDE_DIR)/fine.hpp Makefile
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(REQUIRED_FLAGS) $(CPPFLAGS) $(CXXFLAGS) $(INCLUDES) -Wall -Wextra -Werror -Wno-unused-parameter -MMD -MP -c $< -o $@

$(BUILD_DIR)/%.o: %.cpp Makefile
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(REQUIRED_FLAGS) $(CPPFLAGS) $(CXXFLAGS) $(INCLUDES) -MMD -MP -c $< -o $@

$(TARGET): $(OBJECTS)
	@mkdir -p $(dir $@)
	$(CXX) $(SHARED_FLAGS) $(LDFLAGS) $(OBJECTS) -o $@

clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) $(TARGET)

-include $(OBJECTS:.o=.d)
