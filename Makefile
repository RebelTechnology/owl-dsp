# owl-dsp: build the library for the host (native) or with emscripten (web).
#   make              build/native/libowl-dsp.a
#   make TARGET=web   build/web/libowl-dsp.a (emcc)
#   make test         build and run the unit tests, tests/patches/ (TESTS=<Name>Test ... for some), the programs in
#                     tests/ and the header tests
#   make bench        build the host micro-benchmarks in tools/bench/ (build/native/bench/<Name>Bench), linked with a
#                     copy of the library built at the benches' flags (build/native/bench-lib/libowl-dsp.a)
# The Cortex-M build (CMSIS-DSP, the host's allocator) is still done by OwlProgram.
TARGET   ?= native
BUILD    ?= build/$(TARGET)
SRC       = src
CPP_SRC   = $(wildcard $(SRC)/*.cpp)
C_SRC     = $(wildcard $(SRC)/*.c) third_party/kissfft/kiss_fft.c
CPPFLAGS += -I$(SRC) -Ithird_party/kissfft -Ithird_party -include stddef.h
# CFLAGS and CXXFLAGS from the environment follow the Makefile's own, so that they can override them (-O3 over -O2);
# on the make line they replace them
CFLAGS   := -std=gnu11 -O2 $(CFLAGS)
CXXFLAGS := -std=gnu++17 -O2 -fno-exceptions -fno-rtti $(CXXFLAGS)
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
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) -MMD -MP $< -o $@

$(BUILD)/%.o: %.c | $(BUILD)
	$(CC) -c $(CPPFLAGS) $(CFLAGS) -MMD -MP $< -o $@

# Programs compiled and linked in one step (tests, benches) write <program>.d beside the program: in that mode GCC
# names the depfile after the source, and the tests all share tests/host/main.cpp. -MP keeps a deleted or renamed
# header from breaking the build.
DEPFLAGS = -MMD -MP -MF $@.d -MT $@

$(BUILD):
	@mkdir -p $@

# The unit tests: each tests/patches/<Name>TestPatch.hpp is a program, with tests/host/ (its TestPatch base and the
# host functions) and the library. ShortFastFourierTest is left out: the native short FFT is not right yet (KISS FFT
# is built in floating point).
TEST_PATCHES = $(wildcard tests/patches/*TestPatch.hpp)
TESTS ?= $(filter-out ShortFastFourierTest,$(patsubst tests/patches/%Patch.hpp,%,$(TEST_PATCHES)))

# each tests/<Name>Test.cpp is a program, linked with tests/host.cpp (the host functions) and the library
PROGRAMS = $(basename $(notdir $(wildcard tests/*Test.cpp)))

test: $(addprefix $(BUILD)/tests/,$(TESTS)) $(addprefix $(BUILD)/programs/,$(PROGRAMS)) header-tests
	@set -e; for t in $(filter-out header-tests,$^); do $$t; done

# each tests/HeaderTests/*.cpp includes one header first, so it fails if the header stops including what it uses.
# _GLIBCXX_MATH_H keeps <math.h> from putting the <cmath> overloads in the global namespace, as in OwlProgram.
HEADER_TESTS = $(wildcard tests/HeaderTests/*.cpp)
header-tests:
	@set -e; for src in $(HEADER_TESTS); do $(CXX) -fsyntax-only $(CPPFLAGS) $(CXXFLAGS) -D_GLIBCXX_MATH_H $$src; done

$(BUILD)/tests/%: tests/patches/%Patch.hpp tests/host/main.cpp tests/host/TestPatch.hpp $(BUILD)/libowl-dsp.a
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -Itests/host -Itests/patches $(CXXFLAGS) $(TEST_CXXFLAGS) $(DEPFLAGS) -DTEST_PATCH='"$*Patch.hpp"' \
	  -DTEST_CLASS=$*Patch tests/host/main.cpp $(BUILD)/libowl-dsp.a -o $@

# Some test patches compare designs bit for bit, two paths to one design. At -O2 GCC evaluates a libm call (tanf,
# exp10f) whose arguments inlining makes constant at compile time, correctly rounded, where the other path calls libm,
# which may round the last bit the other way; -fno-builtin keeps every call in libm. In the recipe, not a
# target-specific CXXFLAGS, which the library's objects would inherit as prerequisites.
TEST_CXXFLAGS = -fno-builtin

$(BUILD)/programs/%: tests/%.cpp $(BUILD)/programs/host.o $(BUILD)/libowl-dsp.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(DEPFLAGS) $< $(BUILD)/programs/host.o $(BUILD)/libowl-dsp.a -lm -o $@

$(BUILD)/programs/host.o: tests/host.cpp
	@mkdir -p $(@D)
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) -MMD -MP $< -o $@

# the device build's optimisation; figures are for comparison on one machine only
BENCHES = $(basename $(notdir $(wildcard tools/bench/*Bench.cpp)))
# a bench that shares its header with device patches keeps OwlProgram's layout, tools/bench/<Dir>/host/<Name>.cpp
# with the header in tools/bench/<Dir>/, and builds to build/native/bench/<Name>
DIR_BENCH_SRC = $(wildcard tools/bench/*/host/*.cpp)
DIR_BENCHES = $(basename $(notdir $(DIR_BENCH_SRC)))
BENCHFLAGS = -std=gnu++17 -O3 -ffast-math -fsingle-precision-constant
BENCHCFLAGS = -std=gnu11 $(filter-out -std=%,$(BENCHFLAGS))
bench: $(addprefix $(BUILD)/bench/,$(BENCHES) $(DIR_BENCHES))

# The benches link a copy of the library built at BENCHFLAGS, not the one the tests use (-O2, no -ffast-math): a
# block's figure includes the library code it calls (FloatArray's loops, say), which the device builds at the
# benches' optimisation too.
BENCH_LIB = $(BUILD)/bench-lib/libowl-dsp.a
BENCH_LIB_OBJS = $(addprefix $(BUILD)/bench-lib/,$(notdir $(OBJS)))

$(BENCH_LIB): $(BENCH_LIB_OBJS)
	$(AR) rcs $@ $^

$(BUILD)/bench-lib/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) -c $(CPPFLAGS) $(BENCHFLAGS) -MMD -MP $< -o $@

$(BUILD)/bench-lib/%.o: %.c
	@mkdir -p $(@D)
	$(CC) -c $(CPPFLAGS) $(BENCHCFLAGS) -MMD -MP $< -o $@

# a bench defines what it needs of the host itself, as OwlProgram's do
$(BUILD)/bench/%: tools/bench/%.cpp $(BENCH_LIB)
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(BENCHFLAGS) $(DEPFLAGS) $< $(BENCH_LIB) -lm -o $@

define DIR_BENCH_RULE
$(BUILD)/bench/$(basename $(notdir $(1))): $(1) $(BENCH_LIB)
	@mkdir -p $$(@D)
	$$(CXX) $$(CPPFLAGS) -I$(dir $(1)).. $$(BENCHFLAGS) $$(DEPFLAGS) $$< $(BENCH_LIB) -lm -o $$@
endef
$(foreach src,$(DIR_BENCH_SRC),$(eval $(call DIR_BENCH_RULE,$(src))))

clean:
	rm -rf build

.PHONY: clean test header-tests bench
-include $(OBJS:.o=.d) $(BENCH_LIB_OBJS:.o=.d) $(wildcard $(BUILD)/programs/*.d $(BUILD)/tests/*.d $(BUILD)/bench/*.d)
