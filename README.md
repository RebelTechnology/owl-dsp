# OWL DSP

**A C++ audio DSP library for microcontrollers, and everywhere else.**

About 70 building blocks for synths and effects:

- **Oscillators:** PolyBLEP, wavetable, VOSIM, morphing, quadrature, chirp, noise and others.
- **Filters:** biquads, state-variable, FIR, DC blocker, smoothing.
- **Envelopes, delays and buffers:** ADSR and exponential envelopes, envelope follower, interpolating and
  cross-fading circular buffers.
- **Analysis:** FFT and windows, pitch detection, resampling.
- **Playing and control:** voice allocation, polyphonic and MPE MIDI processing, smoothed and takeover values, tap
  tempo.

Written for real time on small devices: no exceptions, no RTTI, all memory allocated at setup and never while audio
runs, and fast maths tables. On Cortex-M targets it uses CMSIS-DSP for its array maths and FFTs. The same code builds
natively and for WebAssembly, so a patch can be tested on a desktop or in a browser before it goes on the device. It is
the library behind the [OWL](https://www.rebeltech.org) patches, extracted from
[OwlProgram](https://github.com/RebelTechnology/OwlProgram)'s `LibSource` with its history.

## Building

    make                # build/native/libowl-dsp.a, with the host's C and C++ compilers
    make TARGET=web     # build/web/libowl-dsp.a, with emscripten
    make test           # build and run the unit tests (TESTS=FloatArrayTest ... for some)

Include `src/` and `third_party/`. `OwlDsp.h` includes every header of the library. The Cortex-M build is done by
OwlProgram, which provides CMSIS-DSP, the device's allocator and the OWL firmware's FFT tables.

A host provides the functions `owlhost.h` declares: `owl_message()` and `owl_error()`, which show the text
`debugMessage()`, `error()` and a failed `ASSERT` format (the host may keep the pointer until the next call), and on
Cortex-M the CMSIS-DSP FFT initialisation. It sets the fast maths tables at start-up (`fast_pow_set_table`,
`fast_log_set_table`), and provides `new` and `delete`, `malloc` and `free`, and the C maths library. A host that
leaves out one of the functions fails to link: there are no defaults.

## Layout

- `src/`: the library. [docs/USING.md](docs/USING.md) says how to use its blocks and what they guarantee;
  [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md) how to change it.
- `tests/patches/`: the unit tests, one test patch each, which run their checks when constructed. They also build in
  OwlProgram, on its `Patch`-based harness, so they run there too and on an OWL device.
- `tests/host/`: the harness for `make test`: the `TestPatch` base and a `main` with the host functions.
- `third_party/kissfft/`: KISS FFT (Mark Borgerding, BSD license), the FFT of the native and web builds.
- `third_party/polyblep/`: PolyBLEP oscillator (Émilie Gillet, MIT license), used by `PolyBlepOscillator`.
- `src/FmVoice.h` and `src/FmVoice.cpp` port msfa's DX7 laws and tables (Raph Levien, Google Inc., Apache License
  2.0); see `THIRD-PARTY-LICENSES`.

## Licence

GPL-3.0 (`LICENSE`), as in OwlProgram. The third-party code keeps its own license: `THIRD-PARTY-LICENSES` lists it
and reproduces each license, which is also in its folder in `third_party/` (msfa's, ported into `src/FmVoice.h` and
`src/FmVoice.cpp`, is in `THIRD-PARTY-LICENSES` only).

The library is also dual licensed, as in OwlProgram: `LICENSE_VCV.md` records the contributors' transfer of copyright
for the dual licensing, which may allow a commercial license for specific uses. It names OwlProgram's `LibSource`, where
this library's `src/` came from.
