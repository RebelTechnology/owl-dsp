Unreleased
----------

* make test also runs the programs in tests/ and the header tests (each header compiles as a first include); make bench builds the host micro-benchmarks in tools/bench/

v1.0.0
------

* Host interface in owlhost.h: owl_message(), owl_error() and, on Cortex-M, the FFT initialisation; message formatting moved here from OwlProgram; fixed debugMessage() and assert_failed() writing past the message buffer
* Added wrapf(): SineOscillator, FractionalCircularBuffer, InterpolatingCircularFloatBuffer and AntialiasedSquareWaveOscillator wrap without fmodf
* Fixed UpSampler gain with more than one stage, ZeroCrossingPitchDetector state shared between detectors and its filter stages, and the FourierPitchDetector default band; added Resample and PitchDetector unit tests
* CI builds with clang and libc++ on Linux
* Added LICENSE_VCV.md, the dual licence, with its history
* WavFile interleaved reads; fixed WavFile read(all) and 8-bit PCM
* Removed a duplicate MidiProcessor channel pressure branch
* Added OWL_INLINE, in owldefs.h
* Added FDN, a feedback delay network, and its building blocks: DelayLine, RandomLFO, Mixer, T60Filter
* Unit tests moved from OwlProgram, with their history; added make test and CI (GCC, sanitizers, web)
* OwlProgram's LibSource as its own library, with its history
