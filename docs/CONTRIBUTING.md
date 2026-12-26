# Contributing

## Lifecycle

- A patch is set up once, in its constructor (init), before any audio runs. Sample rate and block size are known
  then and don't change.
- After that, `processAudio()` is called once per block, in real time, until the patch is unloaded.
- So: size everything at init, and do only bounded work per block.

## Writing code

- No RTTI, no exceptions, no STL (containers, `std::function`, streams). `<cmath>`, `<cstdint>`, `<cstring>` and
  `std::min`/`std::max` are fine.
- Constructors don't allocate: they take the memory they work on (`FloatArray`, pointers, sizes).
- A class that owns memory has `static T* create(...)`, which allocates and constructs, and
  `static void destroy(T*)`, which frees. See `BiquadFilter`.
- Allocate only at init: never in `process()` or anything called per block or per sample.
- Keep it portable: the same code builds for Cortex-M (with CMSIS-DSP), native and WebAssembly. Put Cortex-M code
  under `#ifdef ARM_CORTEX`, with a portable fallback.
- Talk to the host only through `owlhost.h`; see the README.

## The numeric contract

Every block keeps these, and a new block's tests check them (what they mean for a user: [USING](USING.md)):

- Finite in, finite out: with finite inputs and parameters, the output and the state stay finite and bounded.
- Every block, linear or not, holds that for audio up to ±1e6 (+120 dB above full scale) at any legal setting: no
  argument clips for hotter input. A block that can't take that level without special handling states a lower one in
  its header (`TransistorLadderFilter`'s HQ mode, `ModAllpass` with Thiran reads under fast modulation,
  `BuchlaWavefolder`'s per-sample drive; USING lists them).
- Stable by construction: keep coefficients in their stable range, floor values before a `log` or a division, and
  make self-oscillation saturate rather than grow. No per-sample checks to catch a block's own runaway.
- Non-finite input is the caller's error: a block need not guard against NaN or inf audio or parameters, and may give
  NaN until `reset()`.
- But never a hang or an access out of bounds, even for NaN: check a float where it becomes an index, a length or a
  loop count, where it enters (a setter, a block's start), not in every sample.
- Checks cost nothing measurable a sample: nothing that only catches the caller's errors, NaN, or input past ±1e6 runs
  per sample. Where an audio-rate float becomes an index, an integer mask or compare is enough (a `DelayLine` read
  wraps by its mask).
- Check external data (WAV, wavetable and analysis files, sysex) when it is loaded.
- Under `-ffast-math`, as the devices build, `std::isfinite()` and `std::isnan()` fold to constants and a float
  compare can take NaN as below anything: use `is_finite()` and `fabs_below()` (owlmath.h), which test the bits.

## Tests

Each test is a patch in `tests/patches/<Name>TestPatch.hpp`, running its `CHECK`s when constructed. Add or extend
one with each fix or feature, and check that it fails without the change.

Native, in this repo:

    make test                         # all tests
    make test TESTS=FloatArrayTest    # some
    CFLAGS="-fsanitize=address,undefined -g" CXXFLAGS="-fsanitize=address,undefined -g" make test BUILD=build/sanitize
    CFLAGS="-O3 -ffast-math" CXXFLAGS="-O3 -ffast-math" make test BUILD=build/fastmath    # as the devices build
    # flags go in the environment, after the Makefile's own: on the make line they replace them
    make TARGET=web                   # the web build compiles

The tests don't track header dependencies: after editing a header, `make clean` (or delete
`build/native/tests/<Name>`).

On hardware, from an OwlProgram checkout with this branch in `Libraries/owl-dsp`:

    make TEST=FloatArrayTest CONFIG=Release owl3 load    # owl1, owl2 or owl3: loads to RAM, doesn't store

A passing test plays a sine; a failing one plays noise and shows the failed check and "Tests failed" as the patch's
message. In OwlProgram, `make tests` and `make check` also build and run every patch against the library.

CI runs GCC 14 (see USING on GCC 15.1 and 15.2), clang with libc++, the sanitizers, -O3 -ffast-math and the web build on every PR.

## HISTORY.md

- Newest first, one-line bullets, in the past or present tense, as already there.
- Add your line to the top section in the PR that makes the change. If the top section is a released version,
  start a new `Unreleased` section above it.
- Say what changed for a user of the library (added, fixed, removed, renamed), not how. Group related small fixes
  into one line.

## Pull requests

- Branch from `main`: `fix/...`, `feature/...`, `perf/...`, `tests/...`, `docs/...`, `ci/...`.
- One topic a PR. Commit messages: a one-line summary that names the part changed (`FloatArray: ...`), then, if
  needed, a body saying why.
- Before opening: `make test` passes, and so do the sanitizers and the web build if you touched portable code.
  Device-affecting changes: run the relevant tests on an OWL and give the result in the PR.
- The PR description says what changed, why, and how it was tested, including sizes or cycle counts for performance
  changes.
- PRs are merged with a merge commit, once CI passes and a maintainer approves.

## Releases

Versions are semver tags, `vMAJOR.MINOR.PATCH`, on `main`.

1. Open a `release/vX.Y.Z` PR that renames the `Unreleased` section of `HISTORY.md` to `vX.Y.Z`.
2. Merge it after CI passes.
3. Tag the merge commit and publish a GitHub release with that section as its notes:
   `gh release create vX.Y.Z --target <merge commit> --notes-file <section>`.
4. In OwlProgram, pin the tag: check out `vX.Y.Z` in `Libraries/owl-dsp`, and commit the submodule update with
   the OwlProgram release.
