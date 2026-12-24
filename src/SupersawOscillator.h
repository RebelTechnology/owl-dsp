#ifndef __HyperSaw_h__
#define __HyperSaw_h__

#include <stdint.h>
#include "owlmath.h"
#include "FloatArray.h"
#include "Oscillator.h"
#include "BlepOscillator.h"
#include "Drift.h"

/**
 * Supersaw on BlepOscillator, in two modes (setMode):
 *
 * JP, the default: seven saws with the detune and mix laws Szabo measured
 * on the Roland JP-8000 [Szabo 2010]: one centre saw at the set frequency
 * and three detuned below and three above it.
 * - Detune, x in [0, 1]: voice k runs at f (1 + OFFSETS[k] D(x)). OFFSETS
 *   are Szabo's offsets at maximum detune (the outer pair about -202 and
 *   +177 cents); D(x) is his measured detune curve, read off its 17 points
 *   by linear interpolation (his 11th-order polynomial fit has coefficients
 *   near 1e5 and loses its accuracy in float32). Shallow and nearly linear
 *   to x = 0.5, steeper after, jumping from 0.39 to 1 over the last 1/16.
 * - Mix, x in [0, 1]: the centre gain falls linearly, -0.55366 x + 0.99785,
 *   and each side gain rises as a parabola, -0.73764 x^2 + 1.2841 x +
 *   0.044372; they are equal near x = 0.75. The output is LEVEL times the
 *   gain-weighted sum, LEVEL holding the largest possible sum (all seven
 *   in phase at mix 0.81) within [-1, 1].
 *
 * VIRUS: the Access Virus HyperSaw, up to nine saws, each with a parallel
 * sub saw an octave below. The Virus's own curves are unpublished; these are estimates.
 * - Detune: the same knob and curve D(x), on VIRUS_OFFSETS, nine offsets
 *   spread evenly and symmetrically to the JP's widest, +-0.110.
 * - Density, x in [0, 1] (setDensity): 1 + 8x saws sound, faded in one at
 *   a time (Szabo: the Virus "adds the oscillators' volumes one by one")
 *   in VIRUS_ORDER, the centre first, then outwards alternating above and
 *   below: the saw at place j in the order has gain clamp(1 + 8x - j, 0, 1).
 * - Sub (setSubLevel, 0 to 1, default 0): each sub saw runs at half its
 *   saw's frequency (with its detune and drift) at sub times its gain.
 * - The gains are normalised to constant power, VIRUS_LEVEL^2 over the
 *   sum of the squared saw and sub gains: with random phases the voices
 *   add in power, so density and sub thicken the sound without making it
 *   louder, and VIRUS_LEVEL matches the JP mode's loudness at mix 0.75. In
 *   phase (RESET) the peak reaches 3 sqrt 2 VIRUS_LEVEL, 1.6.
 * - Mix has no effect. Silent saws and subs are not rendered, so density
 *   and sub set the cost; their phases hold while silent.
 * A mode change does not move the phases of the voices both modes share:
 * switching to VIRUS takes the two extra saws and the subs in from silence
 * at new phases (random, or 0 in RESET); switching to JP stops them at
 * once, so change mode at a note-on.
 *
 * Both modes:
 * - Phases (setPhaseMode, applied by trigger(), the note-on):
 *     FREE_RUNNING  trigger() does nothing; the voices start at random
 *                   phases and run on;
 *     RANDOM        each voice takes a new random phase (the JP-8000: the
 *                   phases then hold for the note, as Szabo found phase
 *                   movement within a note audible);
 *     RESET         every voice restarts at phase 0, for the same attack
 *                   each note (a flanging onset, Szabo's Fig. 19).
 *   A phase jump is not bandlimited: a step where the value changes, so
 *   trigger at a note-on, under a starting envelope. The phases come from
 *   a RandomSource seeded by setSeed(), so a render repeats exactly.
 * - Drift (setDrift): each saw's pitch takes its own Drift walk (Drift.h,
 *   seeded from the seed and the saw; a sub follows its saw), read once a
 *   block; the voice's BlepOscillator ramps its frequency over the block. With
 *   the amount 0 (the default) the ratios are exactly 1.
 * - Quality (setQuality): the BlepOscillator kernel of every voice. FOUR_POINT
 *   (default) and TWO_POINT bandlimit each saw; NAIVE is the JP-8000's
 *   plain saws, with their aliasing.
 * - High-pass (setHighPass): a 2-pole Butterworth (TPT state-variable)
 *   high-pass on the sum, its cutoff tracking the set frequency, as Szabo
 *   found in the JP-8000 (he gives no order or Q), or half of it while the
 *   VIRUS subs sound, to keep them. It removes the aliases of the naive
 *   saws that fall below the fundamental, and takes the lowest fundamental
 *   down 3 dB. Off by default.
 *
 * Frequency, detune and drift reach each voice as its BlepOscillator frequency,
 * ramped over the block; the gains are ramped over the block too, so
 * block-rate changes add no step. Latency is BlepOscillator's (getLatency()).
 * Allocation only in create(): the voices, their drifts and a block buffer.
 */
class SupersawOscillator : public Oscillator {
public:
  enum Mode { JP, VIRUS };
  enum PhaseMode { FREE_RUNNING, RANDOM, RESET };
  static constexpr int VOICES = 7;
  static constexpr int CENTRE = 3;
  /** Szabo's Table 1: each voice's frequency offset at maximum detune */
  static constexpr float OFFSETS[VOICES] = {
    -0.11002313f, -0.06288439f, -0.01952356f, 0.0f, 0.01991221f, 0.06216538f, 0.10745242f
  };
  static constexpr int VIRUS_SAWS = 9;
  static constexpr int VIRUS_CENTRE = 4;
  /** The VIRUS saws' offsets at maximum detune: OFFSETS[0] (k - 4) / 4 */
  static constexpr float VIRUS_OFFSETS[VIRUS_SAWS] = {
    -0.11002313f, -0.0825173475f, -0.055011565f, -0.0275057825f, 0.0f,
    0.0275057825f, 0.055011565f, 0.0825173475f, 0.11002313f
  };
  /** The order density brings the VIRUS saws in */
  static constexpr int VIRUS_ORDER[VIRUS_SAWS] = {4, 5, 3, 6, 2, 7, 1, 8, 0};
  /** Every BlepOscillator: the VIRUS saws, then their subs */
  static constexpr int MAX_VOICES = 2 * VIRUS_SAWS;
  /** Szabo's detune curve, measured at these 17 knob positions */
  static constexpr int CURVE_POINTS = 17;
  static constexpr float CURVE_X[CURVE_POINTS] = {
    0.0f, 0.055f, 0.118f, 0.181f, 0.244f, 0.307f, 0.370f, 0.433f, 0.496f,
    0.559f, 0.622f, 0.685f, 0.748f, 0.811f, 0.874f, 0.937f, 1.0f
  };
  static constexpr float CURVE_D[CURVE_POINTS] = {
    0.0f, 0.00967f, 0.02204f, 0.03396f, 0.04676f, 0.05913f, 0.07149f, 0.08385f, 0.09673f,
    0.12153f, 0.14713f, 0.19346f, 0.24342f, 0.29338f, 0.34335f, 0.3928f, 1.0f
  };
  /** The output scale: 1 over the largest gain sum, 4.152 at mix 0.8079 */
  static constexpr float LEVEL = 0.24f;
  /** The VIRUS output's RMS gain: the JP sum's at mix 0.75, LEVEL
   * sqrt(0.5826^2 + 6 0.5925^2) */
  static constexpr float VIRUS_LEVEL = 0.3753f;

private:
  BlepOscillator** osc;
  Drift** drift;
  float* buffer;
  size_t bufferSize;
  RandomSource rng;
  float sr;
  float freq = 0;
  float detune = 0, mix = 0;
  float spread = 0; // D(detune)
  float driftCents = 0;
  float density = 1, subLevel = 0;
  Mode mode = JP;
  PhaseMode phaseMode = RANDOM;
  bool highPass = false;
  float gain[MAX_VOICES]; // the gains reached at the end of the last block
  float s1 = 0, s2 = 0;   // high-pass state

  int voiceCount() const {
    return mode == JP ? VOICES : MAX_VOICES;
  }


  void randomisePhases(int from, int to);
  static uint32_t driftSeed(uint32_t seed, int k);

  float cutoff(float f) const {
    return mode == VIRUS && subLevel > 0 ? 0.5f * f : f;
  }

  // every voice's gain, normalisation included
  void targets(float* t) const;
  // the TPT state-variable high-pass, Butterworth (k = sqrt 2), at fc
  void filter(float* out, size_t n, float fc);
  // Voice k at frequency f added into out, its gain ramped from g0[k] by
  // inc[k] a sample; a voice silent over the chunk is skipped
  void voice(float* out, size_t n, int k, float f, float* g0, const float* inc);
  void chunk(float* out, size_t n, float* g0, const float* inc);

public:
  SupersawOscillator(float sr, BlepOscillator** osc, Drift** drift, float* buffer, size_t bufferSize, uint32_t seed = 0);

  /** The detune curve D(x), x in [0, 1] */
  static float detuneCurve(float x);
  /** Szabo's centre gain at mix x */
  static float centreGain(float x){
    return -0.55366f * x + 0.99785f;
  }
  /** Szabo's gain of each side voice at mix x */
  static float sideGain(float x){
    return (-0.73764f * x + 1.2841f) * x + 0.044372f;
  }
  /** The VIRUS gain, before normalisation, of the saw at place j in
   * VIRUS_ORDER, at density x */
  static float densityGain(int j, float x){
    return std::clamp(1 + 8 * x - j, 0.0f, 1.0f);
  }

  void setMode(Mode m);
  Mode getMode() const {
    return mode;
  }
  /** The saws sounding at full density: 7 in JP, 9 in VIRUS */
  int getSawCount() const {
    return mode == JP ? VOICES : VIRUS_SAWS;
  }

  void setSampleRate(float value);
  float getSampleRate() const {
    return sr;
  }
  /** The centre frequency in Hz; each voice is held to +-sr/2 */
  void setFrequency(float value){
    freq = value;
  }
  float getFrequency(){
    return freq;
  }
  /** Detune knob, 0 to 1, on Szabo's curve */
  void setDetune(float x);
  float getDetune() const {
    return detune;
  }
  /** Mix knob, 0 to 1: the centre against the six side voices (JP) */
  void setMix(float x){
    mix = std::clamp(x, 0.0f, 1.0f);
  }
  float getMix() const {
    return mix;
  }
  /** Density knob, 0 to 1: one saw to nine (VIRUS) */
  void setDensity(float x){
    density = std::clamp(x, 0.0f, 1.0f);
  }
  float getDensity() const {
    return density;
  }
  /** The sub saws' level against their saws', 0 to 1 (VIRUS) */
  void setSubLevel(float x){
    subLevel = std::clamp(x, 0.0f, 1.0f);
  }
  float getSubLevel() const {
    return subLevel;
  }
  /** Saw k's frequency over the centre's, without drift (its sub's is half) */
  float getVoiceRatio(int k) const {
    return 1.0f + (mode == JP ? OFFSETS[k] : VIRUS_OFFSETS[k]) * spread;
  }
  /** Saw k's gain at the current mix (JP, before LEVEL) or density
   * (VIRUS, before normalisation) */
  float getVoiceGain(int k) const {
    if(mode == JP)
      return k == CENTRE ? centreGain(mix) : sideGain(mix);
    int j = 0;
    while(VIRUS_ORDER[j] != k)
      ++j;
    return densityGain(j, density);
  }
  /** Voice k's gain in the output: saws 0 to getSawCount() - 1, then in
   * VIRUS the subs, VIRUS_SAWS + k for saw k's */
  float getOutputGain(int k) const;
  /** Voice k's BlepOscillator, as getOutputGain numbers them */
  BlepOscillator* getVoice(int k){
    return osc[k];
  }
  void setPhaseMode(PhaseMode mode){
    phaseMode = mode;
  }
  PhaseMode getPhaseMode() const {
    return phaseMode;
  }
  void setQuality(BlepOscillator::Quality q);
  BlepOscillator::Quality getQuality() const {
    return osc[0]->getQuality();
  }
  size_t getLatency() const {
    return osc[0]->getLatency();
  }
  /** Per-saw pitch drift bound in cents (0, the default, is off) and the
   * walks' rate in Hz (Drift::setRate) */
  void setDrift(float cents, float rate = 0.5f);
  float getDrift() const {
    return driftCents;
  }
  void setHighPass(bool on){
    if(on && !highPass)
      s1 = s2 = 0;
    highPass = on;
  }
  bool getHighPass() const {
    return highPass;
  }
  /** Restart the phase sequence and the drifts from this seed */
  void setSeed(uint32_t seed);
  /** A note-on: sets the phases of the mode's voices as the phase mode says */
  void trigger();
  /** Every voice to the phase (radians), not bandlimited */
  void setPhase(float p);
  /** The centre voice's phase */
  float getPhase(){
    return osc[mode == JP ? CENTRE : VIRUS_CENTRE]->getPhase();
  }
  /** Every voice to phase 0, and the high-pass cleared */
  void reset();

  /** One sample, the frequency scaled by (1 + fm); parameters apply at once */
  float generate(float fm){
    float out = 0;
    if(mode == JP){
      for(int k = 0; k < VOICES; ++k){
        float ratio = getVoiceRatio(k);
        if(driftCents > 0){
          ratio *= drift[k]->getPitchRatio();
          drift[k]->advance(1);
        }
        osc[k]->setFrequency(freq * ratio);
        gain[k] = getVoiceGain(k) * LEVEL;
        out += gain[k] * osc[k]->generate(fm);
      }
    }else{
      targets(gain);
      for(int k = 0; k < VIRUS_SAWS; ++k){
        float ratio = getVoiceRatio(k);
        if(driftCents > 0){
          ratio *= drift[k]->getPitchRatio();
          drift[k]->advance(1);
        }
        if(gain[k] == 0)
          continue;
        osc[k]->setFrequency(freq * ratio);
        out += gain[k] * osc[k]->generate(fm);
        const int s = VIRUS_SAWS + k;
        if(gain[s] != 0){
          osc[s]->setFrequency(0.5f * freq * ratio);
          out += gain[s] * osc[s]->generate(fm);
        }
      }
    }
    if(highPass)
      filter(&out, 1, cutoff(freq * (1 + fm)));
    return out;
  }
  float generate(){
    return generate(0.0f);
  }
  void generate(FloatArray output);

  static SupersawOscillator* create(float sr, size_t blockSize, uint32_t seed = 0);
  static void destroy(SupersawOscillator* obj);
};

#endif /* __HyperSaw_h__ */
