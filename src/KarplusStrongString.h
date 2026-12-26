#ifndef __KarplusStrongString_h__
#define __KarplusStrongString_h__

#include <stdint.h>
#include "owlmath.h"
#include "DelayLine.h"

/**
 * An extended Karplus-Strong plucked string (Jaffe and Smith 1983; Smith,
 * Physical Audio Signal Processing, "Extended Karplus-Strong Algorithm").
 *
 * The loop, run once per sample with y the string's output:
 *
 *   y[n] = e[n] + A(z) Hb(z) Hd(z) z^-M y[n]
 *
 *   Hd(z) = rho ((1 - S) + S z^-1)     decay: rho shortens, S stretches
 *   Hb(z) = (1 - b) / (1 - b z^-1)     brightness, a one-pole lowpass at
 *                                      2^(1 + 8 brightness) harmonics
 *   A(z)  = (eta + z^-1) / (1 + eta z^-1)   the tuning allpass
 *
 * The excitation e is the input plus a pluck's noise burst through
 *
 *   Hp(z) = (1 - p) / (1 - p z^-1)     pick direction, p in [0, 0.95]
 *   Hc(z) = 1 - z^-(beta P)            pick position, beta of the string
 *   HL: L^(4/3) x + (1 - L) lowpass(x) dynamics, L the level; the lowpass
 *                                      is a one-pole at the fundamental
 *
 * and the output is DC-blocked outside the loop (1 - z^-1) / (1 - R z^-1),
 * R at 5 Hz.
 *
 * Tuning: P = fs / f0 is the loop's phase delay at f0. Hd and Hb's phase
 * delays at w0 = 2 pi f0 / fs are computed exactly; z^-M takes the integer
 * part and the allpass the rest, D in [0.5, 1.5), its coefficient from the
 * exact formula eta = sin(w0 (1 - D) / 2) / sin(w0 (1 + D) / 2) (Jaffe and
 * Smith's tuning; exact at w0, unlike Thiran's eta = (1 - D) / (1 + D),
 * which is exact at DC and goes flat as w0 rises). A lossy loop's mode is
 * off the unit circle, and the loss filters' falling magnitude pulls it
 * below the frequency where the loop phase is 2 pi; the design solves the
 * phase a first-order correction above w0, so the mode lands on it.
 *
 * Decay: setDecay() sets the fundamental's T60. A mode at w decays by the
 * loop gain |H(w)| once per loop group delay tau(w) samples (|H| at radius
 * e^s off the unit circle is |H| e^(-s tau)), so its T60 is
 * -3 tau / (fs log10 |H|). rho is chosen so the loop gain at w0 is
 * 10^(-3 tau(w0) / (fs T60)), capped below 1 (rho < 1 keeps the
 * loop gain below 1 at every frequency, since |Hd| and |Hb| peak at DC at
 * 1). Partial k decays at |Hd Hb|(w_k) per period: S = 0.5 (stretch 0) is
 * the original Karplus-Strong two-point average, S = 0 (stretch 1) loses
 * nothing to Hd above the fundamental's rate; brightness sets the one-pole's
 * cutoff on top, from the second harmonic (0) to the 512th (1, flat over
 * the band but at the lowest notes). Tracking the fundamental keeps the
 * loss a period bounded (under 1 dB at w0) across the keyboard. Where the
 * filters alone lose more than the T60 allows, rho stops at its cap and
 * the string decays faster than set. setDecay(0) or below gives the
 * longest decay, rho at its cap.
 *
 * Pick position: the comb notches harmonics k with k beta whole (beta =
 * 1/4 removes 4, 8, ...); beta 0 turns it off; beta is held to [2 / P,
 * 0.5] (beta and 1 - beta notch the same harmonics). Read by Hermite
 * interpolation, so the notches stay deep at fractional beta P.
 *
 * pluck() starts a burst of uniform noise, P samples long (the classic
 * Karplus-Strong fill, fed in rather than written into the line), with the
 * dynamics level set to its velocity. The input of process() goes through
 * the same excitation chain; defaults (direction 0, position 0, level 1)
 * pass it unchanged, which suits a bow, an external exciter or a
 * sympathetic feed.
 *
 * The loss filters run on the loop's input, ahead of the line
 * (y[n] = e[n] + A(z) z^-M Hb(z) Hd(z) y[n], the same loop), so the line
 * holds the string's signal after a period's filtering and z^-M is a read
 * point on it. Hd's gain rho is applied at the read point, so a decay
 * change reaches the output at once, together with any excitation level
 * that makes up the loss, rather than a period later. A redesign that moves M (the allpass's D passing 0.5 or
 * 1.5, as brightness, stretch or the frequency move) moves the read point
 * by whole samples and changes eta; the allpass's state is then recomputed
 * as if it had always run at the new delay and coefficient, over the last
 * WARM samples at the read point (its pole is at most 0.42, so the
 * remaining transient is below -120 dB; Valimaki, Laakso and Mackenzie
 * 1995). The total delay is continuous across the change, so it doesn't
 * click: a held note's brightness and stretch can move.
 *
 * Setters only record the value: the loop is redesigned once, at the next
 * process(), tick() or getter, however many setters ran since, and the
 * change takes effect there, unramped.
 *
 * Same-sample access, for a junction at the excitation point such as a
 * friction bow (McIntyre, Schumacher and Woodhouse 1983; Smith, PASP,
 * "Bowed Strings"): a sample at a time, readReturn() is the loop's return
 * before this sample's input, readTap(d) the loop d samples back,
 * readPickTap() the input the pick comb subtracts this sample, and tick()
 * runs the sample with its input. With the comb at pick delay c (the bow
 * at the pick position), the string's velocity at the bow before the bow
 * acts is
 *
 *   v = readReturn() - readPickTap() - readTap(P - c)  (readBowVelocity())
 *
 * the waves arriving from both sides: the loop is the wave leaving the
 * bow towards the bridge, the comb's input the bow's force into both
 * directions. tick() and process() give the same output for the same
 * input; settings changed between a sample's reads and its tick() take
 * effect at the next sample. processBowed() runs such a junction, a
 * function of v, a block at a time, with tick()'s output: it reads the
 * line and the comb a chunk at a time, which at a bow near the bridge (a
 * short comb) is a few samples a chunk.
 *
 * Starting from rest: reset() clears both lines whole, which at 20 Hz is
 * two 4096-float lines in one call. resetSpread() gives the same output at
 * a bounded cost a call: it zeroes nothing at once, but each read first
 * zeroes the samples older than the reset that it is about to reach (a
 * block reads a block's span of the loop line at a steady pitch, more when
 * the delay jumps, the zeroed span kept whole), until the line holds
 * nothing older than the reset, zeroed or overwritten by the new note; the
 * reads' checks cost a branch from then on. process() checks its reads
 * once a call, so by default it zeroes no more than it reads (SPREAD 0),
 * and a block costs little more than a ringing one's; tick() checks each
 * sample's, so for each sample it runs TICK_SPREAD more are zeroed either
 * side of the zeroed span on each line, a 4096-float line clean within
 * about 2 blocks of 32.
 *
 * Memory: create() takes a loop line of fs / minFrequency samples and a
 * pick-position line of half its length, each rounded up to a power of
 * two; nothing is allocated while processing.
 */
class KarplusStrongString {
public:
  static constexpr float MAX_PICK_DIRECTION = 0.95f;
  static constexpr float MAX_RHO = 0.999999f;
  /** Samples the allpass's state is recomputed over at a redesign */
  static constexpr int32_t WARM = 16;
  /**
   * resetSpread()'s defaults: samples of each line zeroed either side of
   * what is zeroed, per sample process() runs and per sample tick() runs
   */
  static constexpr int32_t SPREAD = 0;
  static constexpr int32_t TICK_SPREAD = 64;
  /** processBowed()'s shortest chunk; under it, it runs tick()s */
  static constexpr size_t BOW_CHUNK = 3;

private:
  /**
   * A line's samples from before a resetSpread(), zeroed as the reads reach
   * them. Stale sample s was written s + 1 samples before the reset, at
   * index start - 1 - s; [lo, hi] are zeroed (empty while lo > hi), and the
   * newest `written` samples are the new note's, so a read at delay a from
   * the newest sample reaches stale sample a - written, and those past
   * size - 1 - written are overwritten.
   */
  struct Rest {
    bool stale = false;
    size_t start = 0;
    int32_t written = 0, lo = 1, hi = 0;

    void begin(size_t writeIndex){
      stale = true;
      start = writeIndex;
      written = 0;
      lo = 1;
      hi = 0;
    }

    void zero(float* d, int32_t size, int32_t s0, int32_t s1);

    void settle(int32_t size){
      int32_t last = size - 1 - written;
      if(last < 0 || (lo <= 0 && hi >= last))
        stale = false;
    }

    /**
     * Zeroes [s0, s1] of the stale samples, keeping [lo, hi] one span; out
     * of line, as it runs only while a line is stale
     */
    __attribute__((noinline)) void cover(float* d, int32_t size, int32_t s0, int32_t s1);

    /**
     * Reads at delays a0 to a1 from the newest sample are about to run.
     * Reads move a sample nearer the reset each sample, so what they need
     * is zeroed with ahead samples more on that side, and the next reads
     * find it done.
     */
    template<class Line>
    void reach(Line* line, int32_t a0, int32_t a1, int32_t ahead){
      if(!stale)
        return;
      int32_t size = (int32_t)line->getSize();
      int32_t s0 = a0 - written, s1 = a1 - written;
      if(lo > hi || (s0 < lo && lo > 0) || (s1 > hi && hi < size - 1 - written))
        cover(line->getData(), size, s0 - ahead, s1);
    }

    /** 2 n more zeroed, n each way, or all on one side once the other is done */
    template<class Line>
    void spread(Line* line, int32_t n){
      if(!stale)
        return;
      int32_t size = (int32_t)line->getSize();
      if(lo > hi){
        cover(line->getData(), size, 0, 2 * n - 1);
        return;
      }
      int32_t down = std::min(n, lo), up = 2 * n - down;
      cover(line->getData(), size, lo - down, hi + up);
    }

    template<class Line>
    void wrote(Line* line, int32_t n){
      if(stale){
        written += n;
        settle((int32_t)line->getSize());
      }
    }
  };

  DelayLine<NO_INTERPOLATION>* line;
  DelayLine<HERMITE_INTERPOLATION>* pick;
  float sr;
  float minPeriod, maxPeriod;
  // parameters
  float frequency = 440;
  float decay = 2;
  float stretch = 0;
  float brightness = 1;
  float position = 0;
  float direction = 0;
  float level = 1;
  // loop coefficients
  float period;
  int32_t loopDelay;
  float c0, c1, bp, eta;
  float rho;
  float filterDelay;  // Hd and Hb's phase delay at the mode
  bool loopStale = false, pickStale = false;
  // the sample readReturn() has started: the line's sample and the return
  bool held = false;
  float heldX = 0, heldT = 0;
  Rest loopRest, pickRest;
  bool resting = false;  // either line is stale
  int32_t spread = SPREAD, tickSpread = TICK_SPREAD;
  // samples on-demand zeroing runs ahead of the reads (0 with both spreads
  // 0), and tick()s since the last spread, which runs every AHEAD of them
  static constexpr int32_t AHEAD = 32;
  int32_t ahead = AHEAD;
  int32_t ticks = 0;
  // excitation coefficients
  DelayTime pickDelay, pickTapDelay;
  bool comb = false;
  float pp = 0;
  float lp = 0, ld = 1, ll = 0;
  // state
  float s1 = 0, b1 = 0, ax1 = 0, ay1 = 0;
  float dcR, dcx1 = 0, dcy1 = 0;
  float p1 = 0, l1 = 0;
  int32_t burst = 0;
  uint32_t seed = 0x13579bdf;
  static constexpr size_t CHUNK = 32;
  float excitation[CHUNK];
  float delayed[CHUNK];
  // processBowed()'s tap reads
  float tapA[CHUNK], tapB[CHUNK];

  /**
   * x clamped to [lo, hi]; NaN or inf lo (is_finite(): under -ffast-math a float compare can let NaN through), for
   * the settings that make the loop's and the comb's delays, so that those stay finite and the reads a sample at a
   * time need no check
   */
  static float hold(float x, float lo, float hi){
    return is_finite(x) ? std::clamp(x, lo, hi) : lo;
  }

  /**
   * x, a count of samples, truncated to [lo, hi]; NaN lo (fabs_below(): under -ffast-math a float compare can let
   * NaN through), so that a NaN setting never makes a length or an index
   */
  static int32_t samples(float x, int32_t lo, int32_t hi){
    return fabs_below(x, (float)hi) ? std::max((int32_t)x, lo) : x > 0 ? hi : lo;
  }

  /** x clamped to [lo, hi]; NaN lo, for a delay or a read point */
  static float delayIn(float x, float lo, float hi){
    return is_finite(x) ? std::clamp(x, lo, hi) : lo;
  }

  static float phaseDelayOnePole(float b, float w);
  static float phaseDelayTwoPoint(float S, float w);
  static float groupDelayOnePole(float b, float w);
  static float groupDelayTwoPoint(float S, float w);
  static float groupDelayAllpass(float eta, float w);
  /** d ln|H| / dw of the one-pole and of the two-point filter */
  static float slopeOnePole(float b, float w);
  static float slopeTwoPoint(float S, float w);
  static float magnitudeOnePole(float b, float w);
  static float magnitudeTwoPoint(float S, float w);

  float stretchS() const {
    return 0.5f * (1 - stretch);
  }

  /** The one-pole at 2^(1 + 8 brightness) harmonics of the fundamental */
  float brightnessPole(float period) const;

  void updateLoop();
  void updatePick(){
    comb = position > 0;
    if(comb){
      // at least 2: Hermite reads a sample newer than its delay, so a
      // shorter comb would take this sample's input, which a same-sample
      // read (readPickTap(), one less, before the write) doesn't have yet
      float d = delayIn(position * period, 2.0f, pick->getMaxDelay());
      pickDelay = DelayTime(d);
      pickTapDelay = DelayTime(d - 1);
    }
    pickStale = false;
  }

  /** The design onto the settings the setters left, once */
  void refresh(){
    if(loopStale){
      int32_t M0 = loopDelay;
      float eta0 = eta;
      updateLoop();
      loopStale = false;
      if(loopDelay != M0 || eta != eta0)
        warmAllpass();
    }else if(pickStale){
      updatePick();
    }
  }

  /**
   * The allpass's state as if it had run at this delay and coefficient:
   * its input at sample m is the line's sample from m - M, read(M - 1 + n - m)
   * before sample n is written
   */
  void warmAllpass(){
    if(resting)
      restLoop(loopDelay, loopDelay + WARM);
    float x1 = rho * line->read(DelayTime(loopDelay + WARM, 0.0f));
    float y1 = x1;
    for(int32_t k = loopDelay + WARM - 1; k >= loopDelay; --k){
      float x = rho * line->read(DelayTime(k, 0.0f));
      y1 = eta * (x - y1) + x1;
      x1 = x;
    }
    ax1 = x1;
    ay1 = y1;
  }

  /** A process() of n samples's reads, and its spread, after a resetSpread() */
  void restBlock(int32_t n);

  /** The spread for n samples run at rate */
  void spreadBoth(int32_t n, int32_t rate);

  // While resting is false (the lines clean) a read's check is one branch;
  // while it is true, a few compares, and the zeroing out of line only when
  // the read reaches past what is zeroed. resting follows the lines at the
  // writes and spreads.
  void restLoop(int32_t a0, int32_t a1){
    loopRest.reach(line, a0, a1, ahead);
  }

  void restPick(int32_t a0, int32_t a1){
    pickRest.reach(pick, a0, a1, ahead);
  }

  /** n samples written to the loop line, and to the pick line if pickToo */
  void restWrote(int32_t n, bool pickToo);

  /** The loop's return this sample: the allpass on the line at z^-M */
  void startSample(){
    refresh();
    if(resting)
      restLoop(loopDelay - 1, loopDelay - 1);
    heldX = rho * line->read(DelayTime(loopDelay - 1, 0.0f));
    heldT = eta * (heldX - ay1) + ax1;
    held = true;
  }

  void updateDynamics(){
    ld = powf(level, 4.0f / 3);
    ll = 1 - level;
  }

  float noise(){
    seed = seed * 1664525u + 1013904223u;
    return (int32_t)seed * (1.0f / 2147483648.0f);
  }

public:
  KarplusStrongString(const KarplusStrongString&) = delete;
  KarplusStrongString& operator=(const KarplusStrongString&) = delete;

  KarplusStrongString(float sr, DelayLine<NO_INTERPOLATION>* line, DelayLine<HERMITE_INTERPOLATION>* pick);

  /** Hz; held to [fs / line length, fs / 4] and the filters' delays */
  void setFrequency(float f){
    frequency = hold(f, 1.0f, 1e9f);
    loopStale = true;
  }

  float getFrequency(){
    refresh();
    return sr / period;
  }

  /** The loop's phase delay at the fundamental, fs / f0, in samples */
  float getPeriod(){
    refresh();
    return period;
  }

  /** T60 of the fundamental, s; <= 0 for the longest the loop allows */
  void setDecay(float t60){
    decay = t60;
    loopStale = true;
  }

  /** Decay stretch in [0, 1]: S = 0.5 (1 - stretch) */
  void setDecayStretch(float s){
    stretch = hold(s, 0.0f, 1.0f);
    loopStale = true;
  }

  /** Brightness in [0, 1]: the loop one-pole's cutoff, in harmonics */
  void setBrightness(float b){
    brightness = hold(b, 0.0f, 1.0f);
    loopStale = true;
  }

  /** Pick position beta, a fraction of the string from the bridge; 0 off */
  void setPickPosition(float beta){
    position = hold(beta, 0.0f, 0.5f);
    pickStale = true;
  }

  /** The pick comb's delay, samples; 0 with the comb off */
  float getPickDelay(){
    refresh();
    return comb ? pickDelay.toFloat() : 0.0f;
  }

  /** Pick direction p in [0, 0.95]: the excitation one-pole's pole */
  void setPickDirection(float p){
    direction = std::clamp(p, 0.0f, MAX_PICK_DIRECTION);
    pp = direction;
  }

  /** Dynamics level L in [0, 1]: softer is quieter and darker */
  void setLevel(float L){
    level = std::clamp(L, 0.0f, 1.0f);
    updateDynamics();
  }

  float getRho(){
    refresh();
    return rho;
  }

  float getBrightnessPole(){
    refresh();
    return bp;
  }

  float getEta(){
    refresh();
    return eta;
  }

  /** The loop's integer delay M, samples */
  int32_t getLoopDelay(){
    refresh();
    return loopDelay;
  }

  /** Seed of the pluck noise, for repeatable bursts */
  void setSeed(uint32_t s){
    seed = s;
  }

  /** A noise burst of one period at level velocity, into the string */
  void pluck(float velocity = 1){
    refresh();
    setLevel(velocity);
    burst = samples(period + 0.5f, 0, (int32_t)maxPeriod + 1);
  }

  /** Clears the string, the excitation filters and any burst */
  void reset();

  /**
   * reset(), its output the same, with the lines zeroed as they are read
   * and, for each sample run, up to spread (process()) or tickSpread
   * (tick(), every AHEAD of them) samples either side of the zeroed span of
   * each line, rather than at once; both held to [0, 64]
   */
  void resetSpread(int32_t spread = SPREAD, int32_t tickSpread = TICK_SPREAD);

  /** Samples from before a resetSpread() are still in a line */
  bool isSpreading() const {
    return resting;
  }

  /** This sample's loop return, before its input (the sample's first read) */
  float readReturn(){
    if(!held)
      startSample();
    return heldT;
  }

  /**
   * The loop d samples back from this sample's output, d in [1 + the loss
   * filters' delay, period], linearly interpolated: the line holds the loop
   * after Hd's shape and Hb (rho applied at the read), so the read is their
   * phase delay at the mode nearer
   */
  float readTap(float d){
    // NaN to 0 ahead of the index's conversion
    return readLoop(is_finite(d) ? d : 0.0f);
  }

  /**
   * The excitation the pick comb subtracts this sample (after the pick
   * direction filter), 0 with the comb off
   */
  float readPickTap(){
    if(!held)
      refresh();
    if(!comb)
      return 0.0f;
    if(resting)
      restPick(pickTapDelay.samples - 1, pickTapDelay.samples + 2);
    return pick->read(pickTapDelay);
  }

  /**
   * The string's velocity at the bow before this sample's bow force, the
   * waves arriving from both sides: the bow at the pick comb's point (its
   * return alone with the comb off)
   */
  float readBowVelocity(){
    float t = readReturn();
    if(!comb)
      return t;
    return t - readPickTap() - readLoop(period - pickDelay.toFloat());
  }

  /** One sample of process(): the output for the input in */
  float tick(float in){
    return resting ? tickResting(in) : tickSample<false>(in);
  }

private:
  /** readTap() of a finite d (the settings keep period and the pick delay finite) */
  float readLoop(float d){
    if(!held)
      refresh();
    float k = std::clamp(d - filterDelay - 1, 0.0f, maxPeriod);
    int32_t i = (int32_t)k;
    float f = k - i;
    if(resting)
      restLoop(i, i + 1);
    float a = line->read(DelayTime(i, 0.0f));
    float b = line->read(DelayTime(i + 1, 0.0f));
    return rho * (a + f * (b - a));
  }

  __attribute__((noinline)) float tickResting(float in){
    return tickSample<true>(in);
  }

  template<bool R>
  float tickSample(float in){
    if(!held)
      startSample();
    held = false;
    float e = in;
    if(burst > 0){
      e += noise();
      burst--;
    }
    p1 = e + pp * (p1 - e);
    e = p1;
    if(comb){
      pick->write(p1);
      if constexpr(R){
        pickRest.wrote(pick, 1);
        pickRest.reach(pick, pickDelay.samples - 1, pickDelay.samples + 2, ahead);
      }
      e -= pick->read(pickDelay);
    }
    l1 = e + lp * (l1 - e);
    e = ld * e + ll * l1;
    float t = heldT;
    ax1 = heldX;
    ay1 = t;
    float y = e + t;
    float u = c0 * y + c1 * s1;
    s1 = y;
    b1 = u + bp * (b1 - u);
    line->write(b1);
    if constexpr(R){
      loopRest.wrote(line, 1);
      if(++ticks >= AHEAD){
        ticks = 0;
        spreadBoth(AHEAD, tickSpread);
      }
      resting = loopRest.stale || pickRest.stale;
    }
    dcy1 = y - dcx1 + dcR * dcy1;
    dcx1 = y;
    return dcy1;
  }

public:
  /**
   * out = the string excited by in (nullptr for none) and any burst;
   * in and out may be the same
   */
  void process(const float* in, float* out, size_t len);

  void generate(float* out, size_t len){
    process(nullptr, out, len);
  }

  /**
   * A junction at the bow point a block at a time: for each sample, in
   * order, out[i] = tick(in[i] + junction(readBowVelocity())), in nullptr
   * for none. The junction is any callable float(float v), the force for
   * the string's velocity v, called once a sample; it may keep state of its
   * own (a ramp, noise). Every read a sample makes is of samples at least
   * the shortest of the loop delay, the tap and the pick comb back, so the
   * three are read a chunk that long at a time and the lines written after
   * it, as process() does; the per-sample arithmetic is tick()'s. Chunks
   * shorter than BOW_CHUNK (a comb under 4 samples, the bow at the bridge
   * of the highest notes) run as tick()s, which cost less there.
   */
  template<class Junction>
  void processBowed(Junction&& junction, const float* in, float* out, size_t len){
    refresh();
    held = false;
    // readTap(period - pickDelay), the wave from the bridge side
    int32_t ti = 0;
    float tf = 0;
    size_t most = std::min(CHUNK, (size_t)loopDelay);
    if(comb){
      float k = std::clamp(period - pickDelay.toFloat() - filterDelay - 1, 0.0f, maxPeriod);
      ti = (int32_t)k;
      tf = k - ti;
      most = std::min(most, std::min((size_t)ti + 1, (size_t)pickTapDelay.samples));
    }
    if(most < BOW_CHUNK){
      for(size_t i = 0; i < len; ++i){
        float e = junction(readBowVelocity());
        out[i] = tick(in ? in[i] + e : e);
      }
      return;
    }
    const int32_t n0 = (int32_t)std::min(len, (size_t)0x40000000);
    if(resting)
      spreadBoth(n0, spread);
    const float c0 = this->c0, c1 = this->c1, bp = this->bp, eta = this->eta, rho = this->rho;
    const float pp = this->pp, lp = this->lp, ld = this->ld, ll = this->ll;
    const float dcR = this->dcR;
    float s1 = this->s1, b1 = this->b1, ax1 = this->ax1, ay1 = this->ay1;
    float p1 = this->p1, l1 = this->l1, dcx1 = this->dcx1, dcy1 = this->dcy1;
    while(len){
      const size_t n = std::min(len, most);
      const int32_t m = (int32_t)n;
      if(resting){
        restLoop(loopDelay - m, loopDelay - 1);
        if(comb){
          restLoop(ti + 1 - m, ti + 1);
          restPick(pickTapDelay.samples - m, pickTapDelay.samples + 2);
        }
      }
      line->read(delayed, n, DelayTime(loopDelay - m, 0.0f));
      if(comb){
        line->read(tapA, n, DelayTime(ti + 1 - m, 0.0f));
        line->read(tapB, n, DelayTime(ti + 2 - m, 0.0f));
        pick->read(excitation, n, DelayTime(pickTapDelay.samples + 1 - m, pickTapDelay.fraction));
      }
      for(size_t i = 0; i < n; ++i){
        const float x = rho * delayed[i];
        const float t = eta * (x - ay1) + ax1;
        float v = t;
        float c = 0;
        if(comb){
          c = excitation[i];
          const float a = tapA[i];
          v = t - c - rho * (a + tf * (tapB[i] - a));
        }
        float e = junction(v);
        if(in)
          e = in[i] + e;
        if(burst > 0){
          e += noise();
          burst--;
        }
        p1 = e + pp * (p1 - e);
        e = p1;
        if(comb){
          excitation[i] = p1;
          e -= c;
        }
        l1 = e + lp * (l1 - e);
        e = ld * e + ll * l1;
        ax1 = x;
        ay1 = t;
        const float y = e + t;
        const float u = c0 * y + c1 * s1;
        s1 = y;
        b1 = u + bp * (b1 - u);
        delayed[i] = b1;
        dcy1 = y - dcx1 + dcR * dcy1;
        dcx1 = y;
        out[i] = dcy1;
      }
      line->write(delayed, n);
      if(comb)
        pick->write(excitation, n);
      if(resting)
        restWrote(m, comb);
      if(in)
        in += n;
      out += n;
      len -= n;
    }
    this->s1 = s1;
    this->b1 = b1;
    this->ax1 = ax1;
    this->ay1 = ay1;
    this->p1 = p1;
    this->l1 = l1;
    this->dcx1 = dcx1;
    this->dcy1 = dcy1;
  }

  template<class Junction>
  void generateBowed(Junction&& junction, float* out, size_t len){
    processBowed(junction, nullptr, out, len);
  }

  /** A string down to minFrequency Hz */
  static KarplusStrongString* create(float sr, float minFrequency = 20);
  static void destroy(KarplusStrongString* obj);
};

/**
 * A bank of sympathetic strings: every string takes the same input, scaled
 * by the coupling, and the bank's output is their sum times the output
 * gain. Strings that share partials with the input ring on after it stops;
 * the rest stay quiet. Each string is an KarplusStrongString, set through
 * getString(); pluck one to play it directly. Memory: create() takes
 * count strings and two buffers of maxBlock floats; longer process() calls
 * run in maxBlock chunks.
 */
class KarplusStrongStringBank {
private:
  KarplusStrongString** strings;
  size_t count;
  float* feed;
  float* tmp;
  size_t maxBlock;
  float coupling = 1;
  float gain = 1;

  KarplusStrongStringBank(KarplusStrongString** strings, size_t count, float* feed, float* tmp, size_t maxBlock)
    : strings(strings), count(count), feed(feed), tmp(tmp), maxBlock(maxBlock) {}

public:
  KarplusStrongStringBank(const KarplusStrongStringBank&) = delete;
  KarplusStrongStringBank& operator=(const KarplusStrongStringBank&) = delete;

  size_t getSize() const {
    return count;
  }

  KarplusStrongString* getString(size_t i){
    return strings[i];
  }

  /** Input gain into every string */
  void setCoupling(float c){
    coupling = c;
  }

  /** Gain on the strings' sum */
  void setOutputGain(float g){
    gain = g;
  }

  void reset();

  /** out = gain sum_k string_k(coupling in); in may be nullptr, or out */
  void process(const float* in, float* out, size_t len);

  static KarplusStrongStringBank* create(float sr, size_t count, float minFrequency = 20, size_t maxBlock = 128);
  static void destroy(KarplusStrongStringBank* obj);
};

#endif // __KarplusStrongString_h__
