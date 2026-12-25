#ifndef __WindBore_h__
#define __WindBore_h__

#include <stdint.h>
#include "owlmath.h"
#include "DelayLine.h"
#include "RandomLFO.h"

/**
 * A blown bore: a digital waveguide tube closed by a single reed
 * (clarinet-like) or driven by an air jet, the pipe open (flute-like) or
 * stopped (pan pipe, stopped organ flute). Smith, Physical
 * Audio Signal Processing, "Single-Reed Instruments" and "Flutes,
 * Recorders, and Pipe Organs"; Cook's waveguide clarinet and flute (Cook
 * 1992; the Synthesis ToolKit); McIntyre, Schumacher and Woodhouse 1983
 * for the oscillation as a linear resonator closed by a memoryless
 * nonlinearity.
 *
 * The bore is one loop, run once per sample, with r the wave returning to
 * the mouthpiece and u the wave the mouthpiece sends back down the bore:
 *
 *   r[n] = s g A(z) Hl(z) z^-M u[n]
 *
 *   Hl(z) = (1 - b) / (1 - b z^-1)   the bell's loss, a one-pole lowpass at
 *                                    2^(1 + 7 brightness) harmonics
 *   g                                the reflection, the loss a round trip
 *   A(z)  = (eta + z^-1) / (1 + eta z^-1)   the tuning allpass
 *
 * The reed (REED): a cylindrical bore closed at the reed and open at the
 * bell, which inverts the wave (s = -1): the round trip is half a period,
 * L = P / 2 with P = fs / f0, and the loop's modes are the odd harmonics.
 * The mouthpiece is the reed's pressure-controlled reflection (Smith's
 * reed table; Cook's values): with mouth pressure pm and the pressure
 * difference across the reed d = r - pm,
 *
 *   x = offset + slope d,   rho = x held to [-1, 1],   u = pm + rho d
 *
 * rho = 1 is the reed closed (u = r, the bore's closed end), rho = 0 the
 * reed wide open (u = pm). The closing is rounded: over x in [1 - K,
 * 1 + K], K = REED_KNEE, rho = x - (x - 1 + K)^2 / 4K, which meets 1 with
 * zero slope. With a hard corner there the beating reed's edges lock to
 * whole samples, which in the top octave (880 to 1760 Hz) pulls the pitch
 * by up to 6.4 cents either way at the default settings; the knee takes
 * that to 2.7. A wider knee would take it lower, but eats the reed's gain
 * near closing and raises the threshold.
 * Small-signal, u moves by J = rho + slope d rho'(x) (offset + 2 slope d
 * below the knee) per unit of r about the steady d0 the mouth pressure
 * sets, and the bore oscillates once J g |Hl(w0)| > 1: J grows as the
 * pressure pushes the reed shut, so there is a blowing threshold; past
 * the closing pressure the reed stays shut and the bore is silent. In x,
 * J = rho + (x - offset) rho', whatever the slope: its most, in the knee,
 * is 1.11 at the default offset, so the reed speaks only while g |Hl(w0)|
 * is over 0.9 (a reflection of 0.95 and a bell bright enough); a lossier
 * bore stays silent and getThreshold() is NEVER.
 * Pressure 1 is REED_FULL of the pressure at which x reaches 1, (1 -
 * offset) / -slope; the reed is shut for good where x reaches 1 + K
 * (getClosingPressure()).
 *
 * The jet (JET): a bore open at both ends (s = +1, two inversions): L = P
 * and all harmonics. The jet crosses the mouth in a jet delay, about half
 * a period (the jet ratio), and is split by the edge through a sigmoid,
 *
 *   u = ke r - p sigma(kj r[n - Nj] + offset) + pl sigma(offset)
 *   sigma(x) = x - x^3 / 3
 *
 * with x held to [-1, 1] (the jet wholly in or out; the jet's mean flow
 * is taken out: it makes no sound, and through the loop's DC it would move
 * the sigmoid's working point. It is taken out as pl sigma(offset), pl the
 * pressure through a one-pole at MEAN_CUTOFF, so a breath's onset still
 * knocks the bore and starts it without noise), ke the mouth's own
 * reflection (JET_REFLECTION), kj the jet's gain (JET_GAIN) and p the
 * breath pressure. At the fundamental, a delay of half the period turns
 * the jet's sign over, so the two paths add: the loop gain there is
 * g |Hl(w0)| (ke + p kj sigma'(offset)) and the bore oscillates above the
 * pressure that makes it 1; at the even harmonics they cancel. A shorter
 * jet (a smaller ratio, a faster jet) moves the jet's help up to the higher
 * modes: the bore overblows. The offset, the jet's aim off the edge, makes
 * the sigmoid lopsided and puts even harmonics in the sound.
 *
 * The stopped pipe (CLOSED_JET): the jet at the open mouth of a pipe whose
 * far end is closed, which reflects without inverting: one inversion, at
 * the mouth (s = -1), so L = P / 2 as for the reed, the loop's modes the
 * odd harmonics, and a pipe of the same length sounds an octave below the
 * open one (Fletcher and Rossing, the stopped flue pipe). The mouth is the
 * jet's, as above, on r = -t. The jet of half a period adds to ke at the
 * fundamental as in the open pipe (the bore's round trip there is a whole
 * turn either way), so the loop gain, the threshold and the tuning are
 * the open jet's at the same f0; at the even harmonics the bore's round
 * trip turns the wave over, so the bore is antiresonant there and what
 * even harmonics the jet's offset makes stay under their odd neighbours
 * (about 11 dB at the default offset, where the open pipe's 2nd is over
 * its 3rd). The output is t, the wave at the stopped end before its
 * reflection, times CLOSED_JET_OUTPUT.
 *
 * Breath noise: each excitation's pressure is p (1 + noise n), n white
 * noise in [-1, 1) from a seeded RandomSource, or any signal given to
 * process().
 *
 * The output is the wave arriving at the bell, t (r before the bell's
 * sign), DC-blocked (1 - z^-1) / (1 - R z^-1), R at 10 Hz, times
 * REED_OUTPUT, JET_OUTPUT or CLOSED_JET_OUTPUT. The bell's lowpass is
 * the timbre: the reed's square-ish wave at brightness 0.5, the jets'
 * rounder flute-like ones at 0.1 to 0.3.
 *
 * Tuning: the loop's phase delay at w0 = 2 pi / P is L: Hl's phase delay
 * at w0 is computed exactly; z^-M takes the integer part of the rest and
 * the allpass the fraction, D in [0.5, 1.5), its coefficient from
 * eta = sin(w0 (1 - D) / 2) / sin(w0 (1 + D) / 2), exact at w0 (Jaffe and
 * Smith 1983, as in KarplusStrongString.h). The reed's reflection and the jet at
 * half a period add no phase at w0, so a self-sustained oscillation, which
 * holds the loop gain at 1 there, sits on f0; a jet ratio other than 0.5
 * pulls the pitch, as a player's lip does. What is left comes from the
 * waveform's harmonics, which the loss filter and the allpass delay a
 * little less than the fundamental, and from the reed's corners (above):
 * up to 1.7 cents below 880 Hz, up to 4.2 above it at full pressure with a
 * bright bell, under 0.2 with a dark one (the unit test's figures). The
 * stopped pipe sits a little sharp, as a flue pipe does, rising with the
 * pressure: 1.6 to 2.3 cents at pressure 0.6 with a dark bell, 3.5 at full
 * pressure, and pulled by its harmonics up to 7.2 either way in the top
 * octave at full pressure with a bright bell.
 *
 * The loss filter runs on the loop's input, ahead of the line, so z^-M is
 * a read point on it and g is applied at the read. A redesign that moves M
 * (D passing 0.5 or 1.5, as the frequency, brightness or excitation move)
 * recomputes the allpass's state as if it had always run at the new delay
 * and coefficient, over the last WARM samples at the read point (as
 * KarplusStrongString.h does), so the total delay is continuous and a held note can
 * glide. The jet delay ramps to its new length over a process() call, and
 * a pressure set by setPressure() ramps from the last one over the call.
 *
 * Silence: GUARD, a constant far below hearing (-340 dB), is added to u,
 * so the loop's state settles on a tiny normal value rather than decaying
 * into denormals, and the output's DC blocker, which takes that DC away,
 * has its state set to 0 below 1e-20 after each call.
 *
 * Setters only record the value: the loop is redesigned once, at the next
 * process() or getter, however many setters ran since.
 *
 * Memory: create() takes a bore line of fs / minFrequency samples and a jet
 * line of the same, each rounded up to a power of two; nothing is allocated
 * while processing.
 */
class WindBore {
public:
  enum Excitation { REED, JET, CLOSED_JET };
  /** Samples the allpass's state is recomputed over at a redesign */
  static constexpr int32_t WARM = 16;
  /** Pressure 1 as a fraction of the reed's closing pressure */
  static constexpr float REED_FULL = 0.9f;
  /** Half the width of the rounded closing of the reed table */
  static constexpr float REED_KNEE = 0.15f;
  /** What the getters return for a pressure the bore never reaches */
  static constexpr float NEVER = 1e6f;
  /** The mouth's reflection ke and the jet's gain kj */
  static constexpr float JET_REFLECTION = 0.9f;
  static constexpr float JET_GAIN = 0.5f;
  static constexpr float MAX_REFLECTION = 0.999f;
  static constexpr float GUARD = 1e-17f;
  /** Output gains: each excitation peaks near 0.6 to 0.8 at pressure 1 */
  static constexpr float REED_OUTPUT = 1.0f;
  static constexpr float JET_OUTPUT = 0.15f;
  static constexpr float CLOSED_JET_OUTPUT = 0.13f;
  /** Hz: the jet's mean flow follows the pressure through a one-pole */
  static constexpr float MEAN_CUTOFF = 20;
  /** A process() that leaves the loop's state above this, or NaN, resets the bore */
  static constexpr float STATE_LIMIT = 1e9f;

private:
  static constexpr size_t CHUNK = 32;
  DelayLine<NO_INTERPOLATION>* bore;
  DelayLine<HERMITE_INTERPOLATION>* jet;
  RandomSource random;
  float sr;
  float minPeriod, maxPeriod;
  // parameters
  Excitation excitation = REED;
  float frequency = 220;
  float reflection = 0.95f;
  float brightness = 0.5f;
  float reedOffset = 0.7f, reedSlope = -0.3f;
  float jetRatio = 0.5f, jetOffset = 0.2f;
  float noiseLevel = 0;
  float pressure = 0;
  // design
  float period;
  int32_t loopDelay;
  float eta, bp, lossDelay;
  float jetTarget;
  bool stale = true;
  // state
  float pressureNow = 0;
  float pm1 = 0, mk;
  float jetNow;
  float b1 = 0, ax1 = 0, ay1 = 0;
  float dcR, dcx1 = 0, dcy1 = 0;
  float delayed[CHUNK];
  float jetIn[CHUNK];
  float jetOut[CHUNK];

  /** x held to [lo, hi]; NaN or inf: lo (a float compare can't test for NaN under -ffast-math) */
  static float hold(float x, float lo, float hi){
    return fabs_below(x, 1e30f) ? std::clamp(x, lo, hi) : lo;
  }

  /**
   * A block that leaves the loop's state above STATE_LIMIT, or NaN (a NaN or
   * inf pressure or noise sample), would hold it there for good: it resets
   * the bore instead and the block is silent
   */
  void guard(float* out, size_t len);

  static float phaseDelayOnePole(float b, float w);
  static float magnitudeOnePole(float b, float w);

  /** The one-pole at 2^(1 + 7 brightness) harmonics of the fundamental */
  float brightnessPole(float period) const;

  float loopLength(float period) const {
    return excitation == JET ? period : 0.5f * period;
  }

  void design();
  void refresh();

  /**
   * The allpass's state as if it had run at this delay and coefficient:
   * its input at sample m is the line's sample from m - M
   */
  void warmAllpass();

  /** The reed table's reflection and its slope in x */
  static float reedRho(float x);
  static float reedRhoSlope(float x);

  /** The steady mouth pressure that holds the pressure difference at d <= 0 */
  float reedSteadyPressure(float d) const;

  /** du / dr at the steady pressure difference d */
  float reedGain(float d) const;

  /** The loop's gain at the fundamental but for the mouthpiece */
  float boreGain() const;

  float reedScale() const;
  static float sigma(float x);

public:
  WindBore(const WindBore&) = delete;
  WindBore& operator=(const WindBore&) = delete;

  WindBore(float sr, DelayLine<NO_INTERPOLATION>* bore, DelayLine<HERMITE_INTERPOLATION>* jet);

  /**
   * REED (closed-open bore, odd harmonics), JET (open-open, all) or
   * CLOSED_JET (the jet on a stopped pipe, odd harmonics)
   */
  void setExcitation(Excitation e){
    excitation = e;
    stale = true;
  }

  Excitation getExcitation() const {
    return excitation;
  }

  /** Hz; held to [fs / line length, fs / 8] and the loss filter's delay */
  void setFrequency(float f){
    frequency = hold(f, 1.0f, 1e9f);
    stale = true;
  }

  float getFrequency(){
    refresh();
    return sr / period;
  }

  /** fs / f0, samples */
  float getPeriod(){
    refresh();
    return period;
  }

  /** The loop's length L, samples: P / 2 for the reed and the stopped pipe, P for the open one */
  float getBoreLength(){
    refresh();
    return loopLength(period);
  }

  /** The reflection g at the bell, a round trip's loss, in [0, 0.999] */
  void setReflection(float g){
    reflection = hold(g, 0.0f, MAX_REFLECTION);
    stale = true;
  }

  float getReflection() const {
    return reflection;
  }

  /** Brightness in [0, 1]: the bell's lowpass, 2 to 256 harmonics */
  void setBrightness(float b){
    brightness = hold(b, 0.0f, 1.0f);
    stale = true;
  }

  /**
   * The reed table, x = offset + slope d: offset in [0, 0.95] the
   * reflection at rest, slope in [-2, -0.05] the reed's give
   */
  void setReedTable(float offset, float slope){
    reedOffset = hold(offset, 0.0f, 0.95f);
    reedSlope = hold(slope, -2.0f, -0.05f);
    stale = true;
  }

  /** The jet delay as a fraction of the period, in [0.05, 1] */
  void setJetRatio(float r){
    jetRatio = hold(r, 0.05f, 1.0f);
    stale = true;
  }

  /** The jet's aim off the edge, in [-0.9, 0.9]; 0 is symmetric */
  void setJetOffset(float x){
    jetOffset = hold(x, -0.9f, 0.9f);
  }

  /** Breath pressure, 0 to 1 (for the reed, REED_FULL of the pressure that brings x to 1) */
  void setPressure(float p){
    pressure = hold(p, 0.0f, 1e3f);
  }

  float getPressure() const {
    return pressure;
  }

  /** Breath noise, relative to the pressure, in [0, 1] */
  void setNoise(float n){
    noiseLevel = hold(n, 0.0f, 1.0f);
  }

  void setSeed(uint32_t s){
    random.setSeed(s);
  }

  float getEta(){
    refresh();
    return eta;
  }

  float getBrightnessPole(){
    refresh();
    return bp;
  }

  /** The loop's integer delay M, samples */
  int32_t getLoopDelay(){
    refresh();
    return loopDelay;
  }

  /** The jet delay the jet ramps to, samples */
  float getJetDelay(){
    refresh();
    return jetTarget;
  }

  /** The small-signal loop gain at the fundamental, at pressure p */
  float getLoopGain(float p);

  /**
   * The blowing threshold: the least pressure at which the small-signal
   * loop gain at the fundamental is 1 (for the jet at a ratio of 0.5);
   * NEVER if the bore can't oscillate
   */
  float getThreshold();

  /** The pressure past which the reed is shut for good; NEVER for the jets */
  float getClosingPressure();

  /** Clears the bore, the jet and the filters; the pressure ramps from 0 */
  void reset();

  /**
   * out = the bore's output. pressure: the breath, a sample at a time
   * (nullptr: setPressure()'s, ramped over the call); noise: the breath
   * noise signal (nullptr: white noise), times setNoise()'s level. Any of
   * the buffers may be the same.
   */
  void process(const float* pressure, const float* noise, float* out, size_t len);

  void generate(float* out, size_t len){
    process(nullptr, nullptr, out, len);
  }

  /** A bore down to minFrequency Hz */
  static WindBore* create(float sr, float minFrequency = 20);
  static void destroy(WindBore* obj);
};

#endif // __WindBore_h__
