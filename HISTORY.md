Unreleased
----------

* A numeric contract (docs/CONTRIBUTING.md, docs/USING.md): finite input up to ±1e6 gives finite, bounded output in every block, with a few stated limits; non-finite input is not defended against, but never hangs or reads out of bounds; added is_finite() (owlmath.h), and a CI job runs the tests with -ffast-math as the devices build; CI builds with GCC 14, as GCC 15.1 and 15.2 miscompile some blocks with FMA (docs/USING.md)
* Added physical models: ModalResonatorBank (a bank of resonant modes, with a thin-plate model), KarplusStrongString and KarplusStrongStringBank (extended Karplus-Strong plucked strings, Jaffe and Smith), WindBore (a waveguide bore blown by a reed or an air jet, open or stopped) and DrumVoices (808 and 909-style bass drums, snare, hi-hat, clap, tom, a tuned bass drum and a roll generator)
* Added fabs_below() (owlmath.h): |x| below a limit, false for NaN and inf, an integer test of the bits that holds under -ffast-math
* Added oscillators: BlepOscillator (bandlimited saw, pulse and triangle with sync and through-zero FM), MipWavetableOscillator (a mip-mapped wavetable oscillator), WavetableWarpOscillator (wavetable warps: bend, formant, spectrum and sync), SupersawOscillator (JP-8000 and Virus-style supersaws), FmOperator (six-operator FM in the manner of the DX7, with its envelopes, algorithms, LFO and voice sysex, after msfa) and AdditiveOscillator (a bank of sine partials with analysis envelopes)
* Added filters and nonlinear blocks: TransistorLadderFilter (a zero-delay-feedback transistor ladder), DiodeLadderFilter (a 303-style diode ladder), Korg35Filter (MS-20 lowpass and highpass), AdaaWaveshaper (antiderivative-antialiased waveshaping), BuchlaWavefolder (a Buchla 259 wavefolder), LowPassGate (a 292-style vactrol low-pass gate), FeedbackGovernor (a soft clipper and limiter for feedback loops) and SidechainDucker (sidechain ducking for wet signals)
* Added FDN, a feedback delay network (Jot and Chaigne), with its delays (FDNDelays), grouped and coupled lines (FDNCoupling), delay modulation (FDNModulation), a time-varying band split (FDNBandSplit) and tone correction (FDNToneCorrector); T60Filter attenuation filters designed from reverberation times; VelvetMatrix and VelvetNoise (velvet feedback matrices and velvet-noise FIRs); EarlyReflections; SpringTank (a spring reverb from stretched allpass cascades); Freeze (freeze and infinite modes for any feedback loop)
* Added delay lines and the blocks built on them: DelayLine (fractional delays, Hermite, Lagrange and Thiran reads), ModulatedDelay (an LFO-modulated, rate-limited read), Allpass (Schroeder, nested and modulated allpasses), Diffuser (multichannel Hadamard diffusion, allpass FDN), BBDLine (bucket-brigade delay), TapeStage (tape saturation, EQ and transport), Decimator (sample-rate and bit-depth reduction) and RateChanger (a variable internal process rate); InterpolationMethod has LAGRANGE3_INTERPOLATION and THIRAN_INTERPOLATION
* Added DspHelpers (interpolation weights, crossfade laws, shelving coefficients), Mixer (Householder, Hadamard, circulant and dense channel mixing, time-varying matrices), ParamResponse (parameter glide, smoothing, takeover, morphs and macros), Drift (analog-style per-voice pitch and cutoff drift), RcEnvelope (an ADSR with analog RC curves), RandomLFO (seeded random source, random LFO, band-limited noise), StepLfo (tempo-synced step LFO) and QuadratureLFO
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
