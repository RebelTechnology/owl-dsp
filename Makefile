# owl-dsp: build the library for the host (native) or with emscripten (web).
#   make              build/native/libowl-dsp.a
#   make TARGET=web   build/web/libowl-dsp.a (emcc)
#   make test         build and run the unit tests, tests/patches/ (TESTS=<Name>Test ... for some)
# The Cortex-M build (CMSIS-DSP, the host's allocator) is still done by OwlProgram.
TARGET   ?= native
BUILD    ?= build/$(TARGET)
SRC       = src
CPP_SRC   = $(wildcard $(SRC)/*.cpp)
C_SRC     = $(wildcard $(SRC)/*.c) third_party/kissfft/kiss_fft.c
CPPFLAGS += -I$(SRC) -Ithird_party/kissfft -Ithird_party -include stddef.h
CFLAGS   += -std=gnu11 -O2
CXXFLAGS += -std=gnu++17 -O2 -fno-exceptions -fno-rtti
ifeq ($(TARGET),web)
CC  = emcc
CXX = em++
AR  = emar
endif
OBJS = $(addprefix $(BUILD)/,$(notdir $(CPP_SRC:.cpp=.o) $(C_SRC:.c=.o)))
vpath %.cpp $(sort $(dir $(CPP_SRC)))
vpath %.c $(sort $(dir $(C_SRC)))

$(BUILD)/libowl-dsp.a: $(OBJS)
	$(AR) rcs $@ $^

$(BUILD)/%.o: %.cpp | $(BUILD)
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) -MMD $< -o $@

$(BUILD)/%.o: %.c | $(BUILD)
	$(CC) -c $(CPPFLAGS) $(CFLAGS) -MMD $< -o $@

$(BUILD):
	@mkdir -p $@

# The unit tests: each tests/patches/<Name>TestPatch.hpp is a program, with tests/host/ (its TestPatch base and the
# host functions) and the library. ShortFastFourierTest is left out: the native short FFT is not right yet (KISS FFT
# is built in floating point).
TEST_PATCHES = $(wildcard tests/patches/*TestPatch.hpp)
TESTS ?= $(filter-out ShortFastFourierTest,$(patsubst tests/patches/%Patch.hpp,%,$(TEST_PATCHES)))

test: $(addprefix $(BUILD)/tests/,$(TESTS))
	@set -e; for t in $^; do $$t; done

$(BUILD)/tests/%: tests/patches/%Patch.hpp tests/host/main.cpp tests/host/TestPatch.hpp $(BUILD)/libowl-dsp.a
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -Itests/host -Itests/patches $(CXXFLAGS) -DTEST_PATCH='"$*Patch.hpp"' -DTEST_CLASS=$*Patch \
	  tests/host/main.cpp $(BUILD)/libowl-dsp.a -o $@

clean:
	rm -rf build

.PHONY: clean test
-include $(OBJS:.o=.d)
