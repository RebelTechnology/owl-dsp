#ifndef __AdditiveBank_h__
#define __AdditiveBank_h__

#include <stdint.h>
#include "owlmath.h"
#include "FloatArray.h"
#include "Oscillator.h"

/**
 * A bank of N sine partials (additive synthesis), each at a ratio of the
 * fundamental with its own amplitude, and optionally a breakpoint envelope
 * of ratio and amplitude from an analysis file (loadAnalysis()).
 *
 * Each partial is a recursive sine, the "magic circle" (Gordon and Smith
 * 1985):
 *
 *   out += a y,   x' = x - e y,   y' = y + e x',   e = 2 sin(w / 2)
 *
 * three multiply-adds per partial per sample, four with an amplitude ramp
 * (partials go in fours, which share the output's load and store). With
 * y = sin(theta), x holds
 * cos(theta - w / 2), and x^2 + y^2 - e x y = cos^2(w / 2) exactly: the map
 * has determinant 1, so the level neither grows nor decays, and its
 * frequency is set by e, well conditioned down to DC (where the direct
 * two-pole form, 2 cos(w), loses its frequency in single precision).
 * Rounding still walks the level, so at the start of every generate() call
 * each sounding partial is put back on the unit orbit by one Newton step on
 * that invariant; the level then stays within about 1e-6 of its set value
 * however long the bank runs (ten minutes: under 1e-6 dB), and the phase
 * advances at the float e's frequency: within 0.001 cents of the set one,
 * but near Nyquist, where e nears 2 and its float steps are coarse, only
 * within a few 1e-6 (under 0.01 cents).
 *
 * A frequency change keeps the phase: theta is recovered from (x, y) and the
 * old e, and x is set from it for the new e. e comes from an 11th-order
 * Taylor sine (within 6e-8 up to Nyquist), so retuning costs a polynomial,
 * a square root and a division per partial per call, only for the partials
 * whose frequency changed; otherwise a call costs a Newton step (about ten
 * operations) per sounding partial.
 *
 * Nyquist culling: each call, a partial at or above the cutoff
 * (setCutoff(), at most fs / 2) is silent. Rounding in the recursion walks
 * each partial's phase, a skirt of noise around it that rises with its
 * frequency, as cos(w / 2) falls (at 48 kHz, its power off the partial's
 * lobe re the partial: -130 dB at 5 kHz, -95 dB at 20 kHz, -93 dB at
 * 0.49 fs, -78 dB 27 Hz below Nyquist). The default cutoff, 0.49 fs, leaves
 * out that last, noisiest and inaudible 1% below Nyquist. One that crosses it
 * after a pitch change fades out over that call at its old frequency, so it
 * never sounds above the cutoff; one that comes back below it fades in. A
 * silent partial costs nothing per sample: only the sounding ones are
 * processed (getActiveCount()).
 *
 * Changes (setFrequency(), the partial setters, the envelope time) take
 * effect over the next generate() call: each partial's frequency steps at its
 * start, phase-continuous, and its amplitude moves linearly across it, from
 * the value it reached to the new target, so block-rate changes add no step.
 * reset() also snaps the amplitudes to their targets for the next call.
 * generate(float) and generate(float fm) are one-sample calls, which do that
 * per-call work every sample: use the block calls.
 *
 * Analysis files: a flat float array (as stored in a resource),
 *
 *   P, N_0 ... N_{P-1}, then for each partial k, N_k breakpoints of
 *   (time s, frequency ratio re the fundamental, amplitude)
 *
 * with times non-decreasing within a partial. The bank keeps a pointer into
 * the array (it is not copied), so it must outlive the bank's use of it.
 * Each call's target is the envelope at the end of the call, linearly
 * interpolated, held at the first and last breakpoints, times the partial's
 * gain (setAmplitude(); 1 after loading). The envelope's time starts at 0 on
 * trigger() or reset() and advances at setEnvelopeRate() (1: real time).
 * A breakpoint on a call boundary is met exactly at that sample.
 *
 * Memory: 14 words per partial, allocated by create(); nothing while
 * processing.
 */
class AdditiveOscillator : public Oscillator {
public:
  static constexpr float MAX_CUTOFF = 0.5f; // of fs
  /** setEnvelopeRate()'s largest, keeping the envelope's sample count in range */
  static constexpr float MAX_ENVELOPE_RATE = 1000.0f;
  static constexpr float DEFAULT_CUTOFF = 0.49f; // of fs

private:
  // what the per-sample loop reads
  struct State {
    float x, y; // y = sin(theta), x = cos(theta - w / 2)
    float e;    // 2 sin(w / 2)
    float amp;  // the amplitude reached
  };
  struct Partial {
    float ich;         // 1 / cos(w / 2) of e
    float ratio, gain; // set ratio and amplitude
    float hz;          // the frequency of the last call
    const float* env;  // breakpoints (time, ratio, amplitude), or none
    uint32_t points, seg;
  };
  float sr;
  size_t size;
  size_t count = 0;  // partials in use
  size_t span = 0;   // partials to visit: count, or more while dropped ones fade
  size_t active = 0; // partials processed by the last call
  float freq = 0;
  float cutoff;
  float rate = 1;
  uint32_t whole = 0; // envelope time, samples
  float frac = 0;
  bool snap = false;
  bool rated = false; // the sample rate changed: retune every partial
  State* state;
  Partial* partial;
  uint32_t* list;
  float* ramp;
  float* goal;

  AdditiveOscillator(float sr, size_t size, State* state, Partial* partial, uint32_t* list,
               float* ramp, float* goal);

  /** sin(u) for |u| <= pi / 2, by its Taylor series to u^11 */
  static float sine(float u);

  /**
   * Puts partial k on the unit orbit, retuned to e. Written in x - y and
   * 2 - e (exact in float for e >= 1), so that near Nyquist, where
   * cos(w / 2) is small, neither the invariant nor cos(theta) loses its
   * precision to cancellation.
   */
  void retune(size_t k, float e);

  float envelopeTime() const {
    return ((float)whole + frac) / sr;
  }

  /** Partial k's envelope at time t: its ratio and amplitude */
  void envelope(Partial& p, float t, float& r, float& a);

  void render(float* out, size_t n, float scale);

public:
  using Oscillator::generate;

  size_t getSize() const {
    return size;
  }
  /** Partials in use, at most getSize(); dropped ones fade over the next call */
  void setPartialCount(size_t n){
    count = std::min(n, size);
  }
  size_t getPartialCount() const {
    return count;
  }
  /** Partials processed by the last call: in use, below the cutoff and not
   * silent, or fading out */
  size_t getActiveCount() const {
    return active;
  }
  void setPartial(size_t k, float ratio, float amplitude){
    if(k < size){
      partial[k].ratio = ratio;
      partial[k].gain = amplitude;
    }
  }
  void setRatio(size_t k, float ratio){
    if(k < size)
      partial[k].ratio = ratio;
  }
  float getRatio(size_t k) const {
    return k < size ? partial[k].ratio : 0;
  }
  /** Partial k's amplitude (with an analysis loaded, its gain on the envelope) */
  void setAmplitude(size_t k, float amplitude){
    if(k < size)
      partial[k].gain = amplitude;
  }
  float getAmplitude(size_t k) const {
    return k < size ? partial[k].gain : 0;
  }
  /** The first n partials at the amplitudes given, and n in use */
  void setAmplitudes(const float* amplitudes, size_t n);
  /**
   * The first n partials at the ratios of a stiff string,
   * k sqrt(1 + B k^2), k = 1..n (B = 0: harmonic), and n in use;
   * amplitudes are kept.
   */
  void setHarmonics(size_t n, float inharmonicity = 0);
  /** The frequency partial k had over the last call, Hz (its cull test's) */
  float getPartialFrequency(size_t k) const {
    return k < size ? partial[k].hz : 0;
  }

  /** The fundamental, Hz; every partial is at its ratio of it */
  void setFrequency(float hz){
    freq = hz;
  }
  float getFrequency(){
    return freq;
  }
  void setSampleRate(float value){
    if(value > 0){
      // the cutoff keeps its fraction of fs
      cutoff *= value / sr;
      sr = value;
      rated = true;
    }
  }
  float getSampleRate() const {
    return sr;
  }
  /** Partials at or above hz are silent (at most fs / 2; DEFAULT_CUTOFF fs
   * until set) */
  void setCutoff(float hz){
    cutoff = std::clamp(hz, 0.0f, MAX_CUTOFF * sr);
  }
  float getCutoff() const {
    return cutoff;
  }

  /**
   * Envelopes from an analysis array (see the class notes): P partials in
   * use, each on its breakpoints with gain 1, and the envelope time at 0.
   * False, and the bank unchanged, if the array is malformed, longer or
   * shorter than its counts, or has more partials than the bank.
   */
  bool loadAnalysis(const float* data, size_t len);
  /** Back to the set ratios and amplitudes, without envelopes */
  void clearAnalysis();
  bool hasAnalysis() const {
    return size > 0 && partial[0].env != nullptr;
  }
  /** The envelopes from time 0 */
  void trigger();
  /** Envelope time per second of output (>= 0; 1 plays the analysis as is) */
  void setEnvelopeRate(float r){
    // it becomes a count of samples: NaN and inf to 0
    rate = is_finite(r) && r > 0.0f ? std::min(r, MAX_ENVELOPE_RATE) : 0.0f;
  }
  float getEnvelopeRate() const {
    return rate;
  }
  /** Seconds into the envelopes, at the end of the last call */
  float getEnvelopeTime() const {
    return envelopeTime();
  }

  /** Every partial to phase ratio x phase (radians), its last call's ratio */
  void setPhase(float phase);
  /** Partial 0's phase, in [0, 2 pi) */
  float getPhase();
  /** Every phase to 0, the envelopes from time 0, and the amplitudes at
   * their targets (no ramp) on the next call */
  void reset();

  void generate(FloatArray output){
    render(output.getData(), output.getSize(), 1);
  }
  /** A block with the fundamental scaled by 1 + the mean of fm over it (its first output length samples) */
  void generate(FloatArray output, FloatArray fm);
  float generate(){
    float y;
    render(&y, 1, 1);
    return y;
  }
  float generate(float fm){
    float y;
    render(&y, 1, 1 + fm);
    return y;
  }

  static AdditiveOscillator* create(float sr, size_t partials);
  static void destroy(AdditiveOscillator* obj);
};

#endif // __AdditiveBank_h__
