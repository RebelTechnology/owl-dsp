# Using owl-dsp

How to use the library's blocks in a patch or another host. For building, see the [README](../README.md); for
changing the library, [CONTRIBUTING](CONTRIBUTING.md).

## Setting up

- Create blocks once, at init (in the patch's constructor), when the sample rate and block size are known. They don't
  change afterwards.
- A block that owns memory is made with `create(...)` and freed with `destroy(...)`: `T* t = T::create(sr, ...);`
  then `T::destroy(t);`. Its constructor doesn't allocate, so a plain `T t(...)` is only for blocks that take their
  memory from the caller (`FloatArray`s, pointers and sizes).
- Don't copy a block that owns memory: keep the pointer. Some delete their copy constructor; in the others a copy
  shares the memory, and destroying both frees it twice.
- Nothing allocates while audio runs: `process()`, the setters and the per-sample calls don't. The calls that do, or
  that take far longer than a block, say so and belong at init: building tables from a file or a wave
  (`MipWavetableOscillator::load()` and `loadWav()`, `AntialiasedWavetable::setWavetable()`) and the FDN delay
  searches. Blocks with costly redesigns (FDN, `MipWavetableOscillator`'s frames) can spread them over several blocks.

## Processing

- Most blocks have a block call, `process(input, output)` or `process(FloatArray ...)`, and many a per-sample one,
  `process(float)`. Prefer the block call: it is faster, and for some blocks (the ladder and Korg35 filters, among
  others) it is where parameter changes are ramped; the per-sample call takes them at once.
- Call setters between blocks, from the same thread as `process()`: the blocks are not thread-safe.
- `reset()` clears a block's state (delay lines, filter memories, envelopes, phases) and ends any ramp at its target,
  keeping the settings. Random sources (`Drift`, `RandomLFO`) continue their sequence.

## What a block guarantees

- With finite input and parameters, the output is finite and bounded.
- Every block holds that for audio up to ±1e6, +120 dB above full scale: sums of many voices and resonant peaks
  before a saturator are fine. The exceptions: `TransistorLadderFilter`'s HQ mode holds it for |drive · input| up
  to 100, and drops out a block that runs away beyond that; `ModAllpass` with Thiran reads holds it only for slow
  modulation (its recursive read rings when the delay moves fast); and `BuchlaWavefolder` takes a drive up to
  `MAX_DRIVE`, which `setDrive()` holds but a per-sample drive must keep to.
- `fast_expf()`, `fast_exp2f()`, `fast_exp10f()` and `fast_powf()` (`owlmath.h`), which are `expf()`, `exp2f()`,
  `exp10f()` and `powf()` on the devices, are correct while the result is a normal float: 2^-126 to 2^128, so
  `expf()` of about -87.3 to 88.7. Nothing clamps the argument: outside that range the result is wrong (a wrong tiny
  value, a negative number, inf or NaN). Keep their arguments in range.
- The filters, delays, reverbs, oscillators and models clamp their parameters to the ranges their headers document.
  The older primitives (`BiquadFilter`, `StateVariableFilter`, the basic oscillators) take them as given: keep them
  in range.
- NaN or inf in is your error: a block doesn't guard against it, and may give NaN until it has finite settings again
  and a `reset()`. A NaN in a feedback block (a filter, delay or reverb) stays in its state until then. It won't hang
  or read out of bounds, though, and the loaders reject files and sysex with non-finite or malformed data.
- The usual sources of NaN and inf in a patch are `1 / x` at 0, `logf(0)`, `sqrtf` of a negative value and an
  unstable feedback loop of its own. Under `-ffast-math`, as the devices build, `std::isfinite()` and `std::isnan()`
  always say finite: test with `is_finite()` or `fabs_below()` from `owlmath.h`.

## Compilers

- GCC 15.1 and 15.2 on x86 with FMA (`-march=x86-64-v3`, `-march=native` on most current CPUs, or `-mfma`) miscompile
  some blocks at `-O3`: their SLP vectoriser fuses a multiply into a butterfly on the wrong operands, which breaks
  `Diffuser` and, under `-ffast-math`, `TVMatrix`. GCC 15.3 compiles a reduced case correctly. With 15.1 or 15.2, build host code with
  `-fno-tree-slp-vectorize` or without FMA, or use GCC 14 or 16.
