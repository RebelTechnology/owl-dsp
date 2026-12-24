#ifndef __MipWavetable_h__
#define __MipWavetable_h__

#include "owlmath.h"
#include "FloatArray.h"
#include "Oscillator.h"

/**
 * Mip-mapped wavetable oscillator: a bank of single-cycle frames, each kept
 * as one band-limited table per octave, scanned with interpolation between
 * frames and crossfaded between mip levels.
 *
 * Tables. A source frame of S samples (a power of two, up to the source
 * length given to create()) is analysed by FFT; its DC and Nyquist bins are
 * dropped. Level j keeps harmonics 1 to K_j = (S_max / 2) >> j, so there are
 * log2(S_max / 2) + 1 levels: 11 for 2048-sample sources, 8 for WaveEdit's
 * 256 (per-octave mips). Level j's table holds
 * L_j = 16 K_j samples, at least 256 and at most the table length given to
 * create(), and is synthesised by inverse FFT with each harmonic k divided by
 * sinc^2(k / L_j), the response of the linear interpolation that reads it,
 * so the harmonics play at their source amplitude. Sixteen samples per
 * highest harmonic keep the interpolation's images (at L_j +- k) 60 dB or
 * more under the signal; at the lowest levels, where the table length caps
 * L_j, the ratio drops (to 2 at level 0 of a 2048-sample source in a
 * 2048-sample table, 4 with the default 4096), for notes below about 50 Hz.
 * A frame of 2048-sample sources with 4096-sample tables takes 67 kB, of
 * 256-sample sources 19 kB: large banks land in SDRAM.
 *
 * Mip selection. Level j plays alias free while K_j |dt| <= 1/2, dt the
 * phase increment in cycles a sample. For u = log2(2 K_0 |dt|) the
 * oscillator plays level floor(u) + 1, the brightest alias-free one, alone
 * over the first half of each octave and crossfades to the next level over
 * the second half (MIP_FADE), so the crossfade is complete before the
 * brighter level's top harmonic reaches fs/2. The top harmonic thus sits
 * between fs/4 and fs/2 (12 to 24 kHz at 48 kHz), never above. Past the
 * last level (a single harmonic, above about 17 kHz at 48 kHz) the output
 * fades to silence by fs/2. The level is chosen once per CHUNK samples from
 * the chunk's largest |dt|, so FM picks the level of its peak, and ramps
 * linearly from the previous chunk's.
 *
 * Scanning. The position, 0 to 1 over the frames in use, selects a point
 * between two adjacent frames, whose tables are mixed linearly (the morph is
 * done on the tables, before the mip crossfade). Frequency and position
 * ramp linearly over each block from their previous values, so block-rate
 * changes add no steps.
 *
 * Loading. setFrame() builds one frame from a single cycle; load() splits a
 * buffer of consecutive cycles; loadWav() reads a RIFF WAVE file in memory
 * (8, 16, 24 or 32-bit PCM or 32-bit float, any channel count) as
 * consecutive frames of frameLength samples: WaveEdit files and the Witch
 * WaveBank's wavetable resources are 64 frames of 256 samples, 16-bit. A
 * frame takes one FFT of the source and one inverse FFT a level to build
 * (on the host, 80 us for a 256-sample frame, 320 us for 2048: see
 * tools/bench/MipWavetableOscillatorBench.cpp): build banks in the patch
 * constructor, or a few frames a block. Tables keep the source's level (the band limit adds the
 * Gibbs overshoot, about 9% on a saw).
 *
 * Building in steps. beginFrame() takes a source and buildStep() then builds
 * it a part a call, to the same tables as setFrame() (to float rounding),
 * so a frame built while the bank plays costs a bounded slice of each
 * block: first the source's FFT, then the levels from the shortest, each
 * as phases of at most `points` samples (level j's table as M = L_j / P
 * interleaved phases t[M m + r], each a P-point inverse FFT), two phases a
 * call in one P-point complex FFT. A level of one phase is written in
 * place; a longer one is staged and copied whole after its last phase, so
 * the oscillator never reads a half-built level; until then it reads the
 * level's earlier contents. getBuildSteps() gives a frame's calls: for a
 * 256-sample source and 2048-sample tables, 11 at 256 points, 20 at 128,
 * 39 at 64. setFrame(), load() and loadWav() cancel a build in progress.
 *
 * The phase is a 32-bit accumulator, so the period is exact to 2^-32 of a
 * cycle. FM is linear and through-zero, as BlepOscillator's: the frequency of each
 * sample is scaled by (1 + fm), held to +-fs/2. No allocation outside
 * create().
 */
class MipWavetableOscillator : public Oscillator {
public:
  static constexpr size_t MAX_LEVELS = 12;
  /** A source sample beyond this, or not a number, is taken as 0 */
  static constexpr float MAX_SAMPLE = 1e4f;
  /** Samples rendered per mip decision */
  static constexpr size_t CHUNK = 32;
  /** Octaves over which one level crossfades into the next */
  static constexpr float MIP_FADE = 0.5f;

private:
  static constexpr size_t MIN_LENGTH = 256;
  static constexpr size_t OVERSAMPLE = 16;
  static constexpr float MAX_INC = 0.49999f;

  float mul;
  size_t maxFrames;
  size_t sourceLength; // S_max
  size_t fftLength;    // the longest table
  size_t levels;
  size_t harmonics[MAX_LEVELS]; // K_j
  size_t length[MAX_LEVELS];    // L_j
  uint32_t bits[MAX_LEVELS];    // log2(L_j)
  size_t offset[MAX_LEVELS];    // of level j in a frame, which ends each level with a guard sample
  size_t stride;                // floats a frame
  float* tables;
  float* work;    // 2 fftLength floats: the source, then a level's complex bins; in steps the staging table and a phase's bins after it
  float* twiddle; // fftLength / 2 complex, exp(-2 pi i k / fftLength)
  float* spectrum; // harmonics 1 to S_max / 2 - 1 of the source, complex
  float* gains;    // level j's harmonic k at gains[gainOffset[j] + k - 1]: 2 / sinc^2(k / L_j)
  size_t gainOffset[MAX_LEVELS];
  size_t frames = 1;

  // the build in steps (beginFrame()): frame, source length, phase length
  // cap, the next unit (level, phase), and whether the source's FFT is due
  size_t buildIndex = 0, buildLength = 0, buildPoints = 0;
  size_t buildLevel = 0, buildPhase = 0;
  bool analysing = false, building = false;

  float ninc = 0, rinc = 0;   // cycles a sample: target and ramp state
  float npos = 0, rpos = 0;   // 0 to 1
  float rmip = -1;            // mip coordinate of the last chunk, < 0 to snap
  uint32_t phase = 0;

  /** In-place forward complex FFT of n (a power of two, up to fftLength) points */
  void fft(float* x, size_t n);

  /**
   * The source's harmonics into spectrum, from its n samples at the start of
   * work: a real FFT, as an n / 2-point complex FFT of the even and odd
   * samples, untangled
   */
  void analyse(size_t n);

  /** Builds frame index from the n source samples at the start of work */
  void build(size_t index, size_t n);

  /** Level j's phase length in a build of `points` */
  size_t phaseLength(size_t j, size_t points) const {
    return std::min(length[j], points);
  }
  /** The unit after (j, r) in build order, false past the last */
  bool nextUnit(size_t& j, size_t& r, size_t points) const;

  /**
   * Adds phase r of level j, as a P-point spectrum, into z (P complex), times
   * 1 (imag false) or i: with M = L / P, t[M m + r] = sum_k 2 Re(c_k e^(2 pi
   * i k r / L) e^(2 pi i k m / P)), so harmonic k's coefficient goes to bin
   * k mod P and its conjugate to bin -k mod P (a real phase), each placed at
   * the negated bin for the forward FFT.
   */
  void addPhase(float* z, size_t j, size_t r, size_t p, bool imag) const;

  /** Writes a built phase (stride 2 in x) into its table, or the staging table */
  void storePhase(const float* x, size_t j, size_t r, size_t p);

  /** The mip coordinate for a peak increment: level floor(m) mixed with
   * level floor(m) + 1 by m - floor(m); levels means silence */
  float mipFor(float peak) const {
    if(peak <= 0)
      return 0;
    float u = log2f(2.0f * harmonics[0] * peak);
    float fl = floorf(u);
    float x = (u - fl - (1 - MIP_FADE)) * (1 / MIP_FADE);
    float m = fl + 1 + std::clamp(x, 0.0f, 1.0f);
    return std::clamp(m, 0.0f, (float)levels);
  }

  inline float read(size_t j, const float* frame0, size_t next, float ff, uint32_t ph) const {
    const float* t0 = frame0 + offset[j];
    const float* t1 = t0 + next;
    uint32_t i = ph >> (32 - bits[j]);
    float fr = (float)(uint32_t)(ph << bits[j]) * 2.3283064365386963e-10f;
    float a0 = t0[i] + fr * (t0[i + 1] - t0[i]);
    float a1 = t1[i] + fr * (t1[i + 1] - t1[i]);
    return a0 + ff * (a1 - a0);
  }

  template<bool FM>
  void block(float* out, const float* fm, size_t n);

public:
  /**
   * @param sr sample rate
   * @param maxFrames the bank's capacity
   * @param maxSource the longest source frame, a power of two, 4 or more
   * @param maxTable the longest table, a power of two, maxSource or more
   */
  MipWavetableOscillator(float sr, size_t maxFrames, size_t maxSource, size_t maxTable);
  MipWavetableOscillator(const MipWavetableOscillator&) = delete;
  MipWavetableOscillator& operator=(const MipWavetableOscillator&) = delete;

  /** The tables and the FFT's buffers, from create() */
  void init();
  ~MipWavetableOscillator();

  void setSampleRate(float sr){
    float f = getFrequency();
    mul = 1.0f / sr;
    setFrequency(f);
  }
  float getSampleRate(){
    return 1.0f / mul;
  }
  /** Frequency in Hz, negative to run backwards; held to +-sr/2 */
  void setFrequency(float freq){
    ninc = std::clamp(freq * mul, -MAX_INC, MAX_INC);
  }
  float getFrequency(){
    return ninc / mul;
  }
  /** Scan position, 0 (the first frame) to 1 (the last frame in use) */
  void setPosition(float p){
    npos = std::clamp(p, 0.0f, 1.0f);
  }
  float getPosition() const {
    return npos;
  }
  /** Jumps the phase (radians), with no correction */
  void setPhase(float p){
    p = wrapf(p * float(1 / (2 * M_PI)), 1.0f);
    phase = (uint32_t)(int64_t)(p * 4294967296.0f);
  }
  float getPhase(){
    return phase * float(2 * M_PI / 4294967296.0);
  }
  /** Phase to 0; frequency, position and mip level jump to their targets */
  void reset(){
    phase = 0;
    rinc = ninc;
    rpos = npos;
    rmip = -1;
  }

  /** Copies n source samples into frame index and builds its tables. n must
   * be a power of two from 4 to the source length; returns false otherwise */
  bool setFrame(size_t index, const float* samples, size_t n);
  bool setFrame(size_t index, FloatArray samples){
    return setFrame(index, samples.getData(), samples.getSize());
  }
  /**
   * Starts building frame index from n source samples (a power of two from
   * 4 to the source length), a step a buildStep() call, each phase at most
   * `points` samples (a power of two, 2 or more, held to half the longest
   * table). Copies the source; returns false, starting nothing, on a bad
   * argument. A build already in progress is dropped where it stands.
   */
  bool beginFrame(size_t index, const float* samples, size_t n, size_t points = 256);
  bool beginFrame(size_t index, FloatArray samples, size_t points = 256){
    return beginFrame(index, samples.getData(), samples.getSize(), points);
  }
  /**
   * One step of the frame begun by beginFrame(): the source's FFT, or one
   * or two phases of a level. Returns true while steps remain, false once
   * the frame is built (and when nothing is being built).
   */
  bool buildStep();
  /** True between beginFrame() and the step that completes the frame */
  bool isBuilding() const {
    return building;
  }
  /** The buildStep() calls a frame takes at `points` (as beginFrame()) */
  size_t getBuildSteps(size_t points = 256) const;

  /** Builds frames 0, 1, ... from consecutive cycles of frameLength samples
   * and plays them; returns the number of frames, 0 if none fit */
  size_t load(FloatArray samples, size_t frameLength);
  /**
   * Builds frames 0, 1, ... from a RIFF WAVE file in memory, channel
   * `channel`, as consecutive frames of frameLength samples (WaveEdit and
   * WaveBank: 256), and plays them. Returns the number of frames, 0 if the
   * file can't be read (the bank is then unchanged).
   */
  size_t loadWav(const void* data, size_t bytes, size_t frameLength = 256, size_t channel = 0);
  /** Frames the position scans, 1 to the capacity */
  void setFrameCount(size_t n){
    frames = std::clamp(n, (size_t)1, maxFrames);
  }
  size_t getFrameCount() const {
    return frames;
  }
  size_t getMaxFrames() const {
    return maxFrames;
  }
  size_t getSourceLength() const {
    return sourceLength;
  }
  size_t getLevels() const {
    return levels;
  }
  /** K_j, the highest harmonic level j may hold */
  size_t getHarmonics(size_t level) const {
    return harmonics[std::min(level, levels - 1)];
  }
  /** Level j of a frame, L_j samples */
  FloatArray getTable(size_t frame, size_t level){
    level = std::min(level, levels - 1);
    return FloatArray(tables + std::min(frame, maxFrames - 1) * stride + offset[level], length[level]);
  }
  /** The mip coordinate for a frequency in Hz: level floor(m) mixed with
   * floor(m) + 1 by m - floor(m); getLevels() is silence */
  float getMip(float freq) const {
    return mipFor(fabsf(std::clamp(freq * mul, -MAX_INC, MAX_INC)));
  }

  float generate(){
    return generate(0.0f);
  }
  /** One sample, the frequency scaled by (1 + fm). Parameters apply at
   * once, without a ramp. */
  float generate(float fm){
    rinc = ninc;
    rpos = npos;
    float out;
    block<true>(&out, &fm, 1);
    return out;
  }
  void generate(FloatArray output){
    block<false>(output.getData(), NULL, output.getSize());
  }
  /** A block with linear through-zero FM: the frequency of each sample is
   * scaled by (1 + fm[i]). In place (output == fm) is allowed. */
  void generate(FloatArray output, FloatArray fm){
    block<true>(output.getData(), fm.getData(), output.getSize());
  }

  /**
   * @param sr sample rate
   * @param maxFrames bank capacity
   * @param maxSource longest source frame (a power of two); 256 for WaveEdit banks
   * @param maxTable longest table (a power of two)
   */
  static MipWavetableOscillator* create(float sr, size_t maxFrames = 64, size_t maxSource = 2048, size_t maxTable = 4096);
  /** A bank of consecutive cycles of frameLength samples, built at once */
  static MipWavetableOscillator* create(FloatArray cycles, size_t frameLength, float sr, size_t maxTable = 4096);
  static void destroy(MipWavetableOscillator* osc){
    delete osc;
  }
};

#endif /* __MipWavetable_h__ */
