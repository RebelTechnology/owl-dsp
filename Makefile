# openware-dsp: build the library for the host (native) or with emscripten (web).
#   make              build/native/libopenware-dsp.a
#   make TARGET=web   build/web/libopenware-dsp.a (emcc)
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

$(BUILD)/libopenware-dsp.a: $(OBJS)
	$(AR) rcs $@ $^

$(BUILD)/%.o: %.cpp | $(BUILD)
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) -MMD $< -o $@

$(BUILD)/%.o: %.c | $(BUILD)
	$(CC) -c $(CPPFLAGS) $(CFLAGS) -MMD $< -o $@

$(BUILD):
	@mkdir -p $@

clean:
	rm -rf build

.PHONY: clean
-include $(OBJS:.o=.d)
