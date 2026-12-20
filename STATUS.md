# Status

Extracted from OwlProgram master (05ed1f8d) `LibSource/` with `git subtree split`, so its 619 commits are kept. Since
then:

- The files that belong to the OWL device stay in OwlProgram and are removed here: `Patch`, `PatchParameter`,
  `Control`, `ColourScreenPatch`, `MonochromeScreenPatch`, `ScreenBuffer`, `Resource`, `StompBox` and
  `VoltsPerOctave` (calibrated per device), `TemplatePatch.hpp` (a `Patch`) and `OpenWareMidiControl.h` (the OWL parameter, button and sysex IDs). `OpenWareLibrary.h` stays in
  OwlProgram too: it includes `OwlDsp.h`, this library's own umbrella header, and those device headers. A header added
  to OwlProgram's `OpenWareLibrary.h` goes into `OwlDsp.h` here by hand.
- `basicmaths.h` includes `heap.h` only on Cortex-M, where `malloc` maps to the device allocator.
- `FastFourierTransform.cpp` and `ShortFastFourierTransform.cpp` include `ProgramVector.h` and `ServiceCall.h` only
  on Cortex-M, where the OWL firmware initialises the CMSIS FFT tables.
- KISS FFT and PolyBLEP are copied from OwlProgram's `Libraries/` into `third_party/`.

Builds: `make` (native, Apple clang) and `make TARGET=web` (emscripten) build every source with no other
dependency. Every source also compiles for the Cortex-M4 (`-DARM_CORTEX`) with OwlProgram's `Source/` and CMSIS
headers on the include path.

## Ties to the host still to remove

| What | Where | Used for |
|---|---|---|
| `message.h`: `debugMessage`, `error`, `assert_failed`, `ASSERT` | arrays, FFTs, buffers | reporting; the host implements them (OwlProgram `Source/message.cpp`) |
| `heap.h`, `pvPortMalloc` / `vPortFree` | `basicmaths.h`, Cortex-M only | the device's memory allocator |
| `ProgramVector.h`, `ServiceCall.h` | the two FFTs, Cortex-M only | the firmware's FFT table initialisation |
| `ARM_CORTEX`, `ARM_MATH_CM4` / `CM7` | arrays, filters, FFTs | choosing the CMSIS-DSP code paths |
| CMSIS-DSP | Cortex-M | the array maths and FFTs; OwlProgram vendors a subset (`libs.mk`) |

## Next

1. A Cortex-M build here: CMSIS-DSP as a pinned submodule from upstream instead of OwlProgram's vendored subset, and
   archives for the M4 and M7 in the same per-target layout as OwlProgram's `Libraries/lib/<PLATFORM>/`.
2. Make the host interface explicit: one header of the functions a host provides (messages, errors, memory, the FFT
   tables), so the library does not include OwlProgram's headers.
3. Tests: OwlProgram's `Tests/` and `TestPatches/` that exercise only the library.
4. OwlProgram consumes the library from a path or a submodule, and its `LibSource/` goes.
