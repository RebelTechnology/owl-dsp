# OpenWare DSP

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

    make                # build/native/libopenware-dsp.a, with the host's C and C++ compilers
    make TARGET=web     # build/web/libopenware-dsp.a, with emscripten

Include `src/` (and `third_party/` for the native FFT). The Cortex-M build is still done by OwlProgram, which provides
CMSIS-DSP and the device's allocator (`STATUS.md`).

## Layout

- `src/`: the library.
- `third_party/kissfft/`: KISS FFT (Mark Borgerding, BSD), the FFT of the native and web builds.
- `third_party/polyblep/`: Olivier Gillet's PolyBLEP oscillator (MIT), used by `PolyBlepOscillator`.
- `STATUS.md`: what is left of the library's ties to the OWL firmware.

## Licence

GPL-3.0 (`LICENSE`), as in OwlProgram. The third-party code keeps its own licence (`third_party/*/`).
