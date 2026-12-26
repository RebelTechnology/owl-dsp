#ifndef __SpringTank_h__
#define __SpringTank_h__

#include "owlmath.h"
#include "DelayLine.h"
#include "BiquadFilter.h"
#include "RandomLFO.h"

// full unrolling of a constant-count loop, so its array stays in registers
#if defined(__clang__)
#define SPRINGTANK_UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__) && __GNUC__ >= 8
#define SPRINGTANK_UNROLL _Pragma("GCC unroll 16")
#else
#define SPRINGTANK_UNROLL
#endif

/**
 * A cascade of M identical stretched first-order allpasses (spectral delay
 * filter, Välimäki, Parker & Abel 2010):
 *
 *   H(z) = [(a + D(z)) / (1 + a D(z))]^M,   D(z) = z^-k
 *
 * Group delay (samples) for an integer stretch k:
 *
 *   tau(w) = M k (1 - a^2) / (1 + 2 a cos(w k) + a^2)
 *
 * With a > 0 it peaks at w k = pi, the transition frequency fs / (2k), and
 * repeats every fs / k; with k = 1 and a < 0 it peaks at DC. Its DC value is
 * M k (1 - a) / (1 + a) for any k.
 *
 * A fractional stretch replaces one unit delay of z^-k with a first-order
 * Thiran allpass (Parker 2011): D(z) = z^-K (eta + z^-1) / (1 + eta z^-1),
 * delay d = k - K in [0.5, 1.5), eta = (1 - d) / (1 + d). D stays allpass, so
 * H does. Up to 0.9 fs / (2k) its group delay follows tau(w) within 2% at
 * k = 5.58 (4300 Hz at 48 kHz), 5% for k >= 6 and 8% for k >= 4.8 (the
 * worst case is d = 0.5 or 1.5); the peak stays within 0.8% of fs / (2k)
 * for k >= 4.8. Stretches below 1.5 are set to 1.
 *
 * Each section is the one-multiply form y = a (x - D{y}) + D{x}. The signal
 * between sections m and m+1 is section m's output and section m+1's input,
 * so D is applied once per signal: M + 1 signals, each with a short history.
 * An integer stretch costs 1 multiply per section, a fractional one 2.
 *
 * Memory: (M + 1) (P + 1) floats, P the power of two above the largest
 * stretch's history; allocated by create(), nothing while processing.
 */
class StretchedAllpassCascade {
public:
  static constexpr float MAX_COEFFICIENT = 0.99999994f; // the float below 1

private:
  size_t sections;
  size_t width;   // sections + 1 signals per time slot
  size_t mask;    // slots - 1
  size_t maxk;
  float* ring;    // slots x width: ring[slot * width + m] = signal m
  float* thiran;  // width: the Thiran output per signal
  size_t pos;
  size_t whole;   // K
  float eta;
  float coefficient;
  float stretch;

  /*
   * Stretches 1 and 2 (eta 0) run section-major, G sections at a time over
   * the block: the group's signals' last samples stay in registers, so
   * each section costs its 3 operations and no memory, and the ring holds
   * only the newest two slots (pos, pos - 1). Two samples per step: at
   * stretch 1 their chains are one section apart, at stretch 2
   * independent, so neither waits on the other's latency. The arithmetic is
   * process()'s general path's, operation for operation. The group sizes
   * keep a group's state (G + 1 or 2 (G + 1) floats) and temporaries in
   * registers: 32 on Arm, 16 on x86-64 (best there, measured, at 6 and 2).
   */
#if defined(__arm__) || defined(__aarch64__)
  static constexpr int UNIT_GROUP = 8;
  static constexpr int TWO_GROUP = 4;
#else
  static constexpr int UNIT_GROUP = 6;
  static constexpr int TWO_GROUP = 2;
#endif
  // processWhole() runs the remainder in groups of 4, 2 and 1
  static_assert(UNIT_GROUP <= 8 && TWO_GROUP <= 4, "group remainder");

  /**
   * Stretch 1, signals 1 to G of the group in h[1..G], their last samples;
   * p, the last sample of its input before the block, becomes signal G's
   * (the next group's input's)
   */
  template<int G>
  void unitGroup(float* io, size_t n, float& p, float* h) const {
    const float a = coefficient;
    float s[G + 1];
    s[0] = p;
    for(int j = 1; j <= G; ++j)
      s[j] = h[j];
    p = s[G];
    size_t i = 0;
    for(; i + 1 < n; i += 2){
      float ua = io[i], ub = io[i + 1];
      float pa = s[0];
      s[0] = ub;
      SPRINGTANK_UNROLL
      for(int j = 1; j <= G; ++j){
        float ta = a * (ua - s[j]) + pa;
        float tb = a * (ub - ta) + ua;
        pa = s[j];
        s[j] = tb;
        ua = ta;
        ub = tb;
      }
      io[i] = ua;
      io[i + 1] = ub;
    }
    if(i < n){
      float u = io[i];
      float q = s[0];
      SPRINGTANK_UNROLL
      for(int j = 1; j <= G; ++j){
        float t = a * (u - s[j]) + q;
        q = s[j];
        s[j] = t;
        u = t;
      }
      io[i] = u;
    }
    for(int j = 1; j <= G; ++j)
      h[j] = s[j];
  }

  /** Stretch 2: as unitGroup(), with the last two samples, c[] and d[] */
  template<int G>
  void twoGroup(float* io, size_t n, float& pc, float& pd, float* c, float* d) const {
    const float a = coefficient;
    float sc[G + 1], sd[G + 1];
    sc[0] = pc;
    sd[0] = pd;
    for(int j = 1; j <= G; ++j){
      sc[j] = c[j];
      sd[j] = d[j];
    }
    pc = sc[G];
    pd = sd[G];
    size_t i = 0;
    for(; i + 1 < n; i += 2){
      float ua = io[i], ub = io[i + 1];
      float pa = sd[0], pb = sc[0];
      sd[0] = ua;
      sc[0] = ub;
      SPRINGTANK_UNROLL
      for(int j = 1; j <= G; ++j){
        float ta = a * (ua - sd[j]) + pa;
        float tb = a * (ub - sc[j]) + pb;
        pa = sd[j];
        pb = sc[j];
        sd[j] = ta;
        sc[j] = tb;
        ua = ta;
        ub = tb;
      }
      io[i] = ua;
      io[i + 1] = ub;
    }
    if(i < n){
      float u = io[i];
      float q = sd[0];
      SPRINGTANK_UNROLL
      for(int j = 1; j <= G; ++j){
        float t = a * (u - sd[j]) + q;
        q = sd[j];
        sd[j] = sc[j];
        sc[j] = t;
        u = t;
      }
      io[i] = u;
    }
    for(int j = 1; j <= G; ++j){
      c[j] = sc[j];
      d[j] = sd[j];
    }
  }

  void processWhole(float* io, size_t n);

public:
  StretchedAllpassCascade(float* ring, float* thiran, size_t sections, size_t slots, size_t maxk);

  size_t getSections() const {
    return sections;
  }

  /** The sections' allpass coefficient, held within +-MAX_COEFFICIENT: at +-1 a section's pole is on the unit circle */
  void setCoefficient(float a){
    coefficient = std::min(std::max(a, -MAX_COEFFICIENT), MAX_COEFFICIENT);
  }

  float getCoefficient() const {
    return coefficient;
  }

  /**
   * Stretch k in samples, in [1, maxStretch]. A change keeps the state but
   * moves the read taps: the output steps, so change it between notes or
   * under a crossfade. Stretches 1 and 2 keep only the last two samples of
   * history, so a change from them to a longer one also reads older
   * samples that are stale.
   */
  void setStretch(float k);

  float getStretch() const {
    return stretch;
  }

  /** Group delay at DC, samples */
  float getDcDelay() const {
    return sections * stretch * (1 - coefficient) / (1 + coefficient);
  }

  /** The integer-stretch group delay tau(w) at w radians per sample */
  float getGroupDelay(float w) const {
    float a = coefficient;
    return sections * stretch * (1 - a * a) / (1 + 2 * a * cosf(w * stretch) + a * a);
  }

  void clear();

  /** Process n samples in place */
  void process(float* io, size_t n);

  float process(float x){
    process(&x, 1);
    return x;
  }

  static StretchedAllpassCascade* create(size_t sections, float maxStretch);

  static void destroy(StretchedAllpassCascade* obj);
};

/**
 * A fixed rational resampler between fs and an internal rate fs q / p
 * (q <= p, q <= MAX_Q): SpringTank's downsampled low branch.
 *
 * Both directions share one Kaiser-windowed sinc (80 dB) at the rate
 * fs q = fi p, cut off at the internal Nyquist frequency, 2 HALF internal
 * samples long: flat (to 1e-4) up to 0.29 fi, and stopped from 0.71 fi.
 * Content up to fi / 4 (SpringTank's fc) is neither aliased by down() nor
 * imaged by up(); the band from fi / 4 to fi / 2 is, partly, and the tank's
 * lowpass at fc removes it. The phases are exact: no table interpolation.
 *
 * down() then up() delays by 2 HALF internal samples (getLatency()), linear
 * phase. Cost per fs sample: about 2 HALF (1 + q / p) multiply-adds; at an
 * integer ratio (q = 1) down() folds the symmetric kernel, HALF (1 + 2 / p)
 * multiplies. Each sum runs in two halves, so the adds don't wait on each
 * other. Memory: 2 HALF maxP + 1 floats of kernel, about 4 HALF maxP / MAX_Q
 * fs samples of input history and 2 HISTORY internal samples (each history
 * written twice, so that a read never wraps).
 */
class SpringTankResampler {
public:
  static constexpr int32_t HALF = 6;
  static constexpr int32_t MAX_Q = 16;
  static constexpr size_t HISTORY = 64;

private:
  float* kernel;   // 2 H + 1 points, H = HALF p, unit sum
  float* input;    // input[i] = input[i + inputMask + 1]
  float* internal; // internal[i] = internal[i + HISTORY]
  size_t inputMask;
  size_t inputPos;
  uint32_t written;  // internal samples given to up()
  uint32_t newest;   // the newest internal sample the next output reads
  int32_t maxP;
  int32_t p, q;
  int32_t downPhase; // F units from the newest input to the next internal sample
  int32_t upPhase;   // F units from the newest internal sample read to the output

  static float besselI0(float x);

  void design();

  SpringTankResampler(int32_t maxP, size_t inputSize, float* kernel, float* input, float* internal);

public:
  /**
   * The ratio p / q nearest to fs / fi = r (r in [1, maxRatio]), q up to
   * MAX_Q, the smaller q of equals; clears the state if it changes
   */
  void setRatio(float r);

  int32_t getP() const {
    return p;
  }

  int32_t getQ() const {
    return q;
  }

  /** fi / fs, q / p */
  float getRatio() const {
    return (float)q / p;
  }

  /** down() to up(), internal samples */
  int32_t getLatency() const {
    return 2 * HALF;
  }

  void reset();

  /** n fs samples in, the internal samples out (at most n): their count */
  size_t down(const float* in, float* out, size_t n);

  /** m internal samples (down()'s count for this block) in, n fs samples out */
  void up(const float* in, size_t m, float* out, size_t n);

  /** maxRatio: the largest fs / fi setRatio() reaches */
  static SpringTankResampler* create(float maxRatio);

  static void destroy(SpringTankResampler* obj);
};

/**
 * Fractional reads of a DelayLine<NO_INTERPOLATION> through an 8-tap
 * Kaiser-windowed sinc (60 dB), the weights interpolated linearly from a
 * table of PHASES per sample: flat within 0.01 dB up to 0.27 of the line's
 * rate, for any fraction and while the delay moves. SpringTank's
 * downsampled loop reads its line here, where fc is a quarter of the rate:
 * a linear read loses up to 3.9 dB per pass there, a Lagrange3 1 dB, and a
 * Thiran allpass, flat when still, rings at each step of its integer part
 * and lengthens a modulated loop's decay by about 10%.
 *
 * The taps reach 3 samples newer than the delay: delays from 4 up.
 * Memory: 16 PHASES floats, each phase's 8 weights and their 8 steps to
 * the next phase. Cost per output: 16 multiply-adds (8 to interpolate the
 * weights); a second tap read with the same weights, 8 more.
 */
class SpringTankSincRead {
public:
  static constexpr int32_t TAPS = 8;
  static constexpr int32_t PHASES = 64;
  static constexpr float MIN_DELAY = TAPS / 2;

private:
  // phase j: table[2 TAPS j + k] = h(t), t = TAPS / 2 - 1 - k + j / PHASES,
  // and table[2 TAPS j + TAPS + k] its step to phase j + 1
  float* table;

  // h: scratch for the prototype, TAPS PHASES + 1 floats
  SpringTankSincRead(float* table, float* h);

  /** sum of w[k] data[b - k]: two halves, so the adds don't wait on each other */
  static float dot(const float* w, const float* data, size_t b, size_t mask);

public:
  /**
   * As DelayLine's ramped block read, before the block's write: out[i] is
   * the i-th of the next len samples to be written delayed by the delay
   * ramping from begin (at out[0]) towards end (out[len]), here plus len
   */
  void read(const DelayLine<NO_INTERPOLATION>& line, float* out, size_t len,
            DelayTime begin, DelayTime end) const {
    read(line, out, NULL, 0, len, begin, end);
  }

  /**
   * read(), and also into near the same ramp nearer by offset samples
   * (offset whole samples less delay, from MIN_DELAY up): the two share
   * their weights, so the second costs 8 multiply-adds
   */
  void read(const DelayLine<NO_INTERPOLATION>& line, float* out, float* near, size_t offset,
            size_t len, DelayTime begin, DelayTime end) const;

  static SpringTankSincRead* create();

  static void destroy(SpringTankSincRead* obj);
};

/**
 * SpringTank's cheaper wide-band cascade (Parker 2011's C_hf): a
 * Linkwitz-Riley crossover at fs / 4 (two 2nd-order Butterworth sections per
 * band; at fs / 4 their a1 is 0), the band below through M / 2 sections of
 * stretch 2 and coefficient a, the band above through N samples of delay
 * and a stretch-2 allpass B(z) = (e + z^-2) / (1 + e z^-2), the two summed.
 *
 * Below fs / 4 the group delay is the M-section stretch-1 cascade's
 * compressed twice in frequency, tau(2 w), from its DC value (the same) at
 * DC to its Nyquist one, M (1 + a) / (1 - a), at fs / 4; above, about that
 * value. Against the stretch-1 cascade's own tau(w) this is a different
 * chirp: an allpass of order 2 (M / 2) has only M / 2 pi of phase to spend
 * below fs / 4, where M sections at a -0.6 spend about 0.84 M pi.
 *
 * The bands' crossover filters share their phase, and N and e give the band
 * above the band below's phase (mod 2 pi) at fs / 4: the cascade's phase
 * there is -M / 2 pi and z^-N B's -N pi / 2 - pi, so N = M - 2 (mod 4); e
 * sets B's group delay there, 2 (1 + e) / (1 - e), 1 to 5 samples (e from
 * -1/3 to 3/7). The cascade's group delay has its minimum T at fs / 4 and
 * rises as T + kappa d^2 either side, kappa = -4 a T / (1 - a)^2, so the
 * bands drift out of phase across the crossover and the sum dips either
 * side of it (Parker's crossover notch); the band above's group delay,
 * T + 0.74 sqrt(kappa) (fitted for M / 2 from 19 to 100, a from -0.3 to
 * -0.7), halves the dip: 0.9 dB per pass at M 200, a -0.6 (1.9 with T),
 * 0.6 dB at M 120. The bands' magnitudes sum to 1, so the loop is stable.
 *
 * Cost per sample: M / 2 multiplies of cascade, 8 of crossover, 1 of B.
 * Memory: the cascade (stretch 2: 20 (M / 2 + 1) bytes) and a delay of the
 * power of two above M + 8 floats.
 */
class SpringTankCrossover {
public:
  /** The 2nd-order Butterworth at fs / 4: g (1 +- z^-1)^2 / (1 + A2 z^-2) */
  static constexpr float G = 0.29289322f;  // 1 / (2 + sqrt(2))
  static constexpr float A2 = 0.17157288f; // (2 - sqrt(2)) / (2 + sqrt(2))
  /** The crossover's group delay at DC, samples: sqrt(2) */
  static constexpr float CROSSOVER_DC_DELAY = 1.41421356f;
  /** The band above's group delay at fs / 4 exceeds the cascade's by SPREAD sqrt(kappa) */
  static constexpr float SPREAD = 0.74f;

private:
  StretchedAllpassCascade* cascade;
  float* ring;   // the band above, before the delay
  size_t mask;
  size_t pos;
  size_t delay;  // N
  float e;
  float yb1, yb2; // B's last outputs
  float lp[8], hp[8]; // per stage: x1, x2, y1, y2

  // one 2nd-order Butterworth at fs / 4, sign +1 lowpass, -1 highpass
  static void stage(float* io, size_t n, float* s, float sign);

  void align();

  SpringTankCrossover(StretchedAllpassCascade* cascade, float* ring, size_t size);

public:
  StretchedAllpassCascade* getCascade(){
    return cascade;
  }

  void setCoefficient(float a){
    cascade->setCoefficient(a);
    align();
  }

  float getCoefficient() const {
    return cascade->getCoefficient();
  }

  /** N, samples */
  size_t getHighDelay() const {
    return delay;
  }

  /** B's coefficient e */
  float getHighCoefficient() const {
    return e;
  }

  /** Group delay at DC, samples: the cascade's and the crossover's */
  float getDcDelay() const {
    return cascade->getDcDelay() + CROSSOVER_DC_DELAY;
  }

  void clear();

  /** Process n samples in place */
  void process(float* io, size_t n);

  float process(float x){
    process(&x, 1);
    return x;
  }

  /** sections: M, the stretch-1 cascade's; the crossover's cascade has M / 2 (at least 1) */
  static SpringTankCrossover* create(size_t sections);

  static void destroy(SpringTankCrossover* obj);
};

/**
 * Spring reverb tank after Välimäki, Parker & Abel 2010 (parametric spring
 * reverberation): two feedback loops, each a stretched allpass cascade and a
 * modulated delay line, summed at the output. Mono in, wet mono out.
 *
 * Low chirps (C_lf): M_lf sections of stretch k = fs / (2 fc) and
 * coefficient a_lf > 0, so the group delay peaks at the transition
 * frequency fc; the loop output goes through an 8th-order Butterworth
 * lowpass at fc, which removes the images of the chirp above fc. The
 * series repeats every period seconds at DC: the delay line holds the
 * period less the cascade's DC group delay.
 *
 *   u = C_lf(x + g_lf v),   v = z^-L u,   y_lf = LP_fc(v)
 *
 * Defaults (Välimäki 2010's parameters at 48 kHz): fc 4300 Hz, period 56 ms,
 * a_lf 0.75, decay 2 s.
 *
 * Wide-band chirps (C_hf): M_hf sections of stretch 1 and coefficient
 * a_hf < 0 (default -0.6: most delay at DC, where the spring's wide-band
 * series has it), a period of period / 2.3 at DC, mixed in at
 * getHighLevel() (default -30 dB). M_hf = 0 leaves the branch out.
 *
 * Successive echoes alternate in polarity: the feedback gains are negative,
 * -10^(-3 period / T60) for the decay T60 (seconds, at DC; frequencies with
 * more group delay recirculate more slowly and ring longer). The wide-band
 * series decays HIGH_DECAY times faster. The output is the loop signal after
 * the delay, so the first arrival comes one period (at DC) after the input.
 *
 * Each delay is modulated by a RandomLFO (getModulationDepth() samples,
 * default 8 at 48 kHz, knots at getModulationRate() Hz), which smears
 * successive echoes as in the paper's filtered-noise delay modulation. The
 * delay ramps linearly over each chunk of up to CHUNK samples; period
 * changes glide with a one-pole of time constant GLIDE seconds (the tape-
 * like "boing"), and keep the delay above the shortest a chunk needs.
 *
 * Drip in [0, 1]: the input's high end (above DRIP_HZ) is boosted up to
 * 4 times (+12 dB) and the result driven into a cubic soft clipper, the
 * drive rising from 1/4 to 4 (output divided by the drive, so small inputs
 * stay linear): loud transients splash. At drip 0 a full-scale input loses
 * under 0.1 dB. Decay, drip, levels and modulation are safe to change
 * live; setFc() moves the cascade taps and steps the output (a tension
 * preset), and setPeriod() glides.
 *
 * Stability: the cascades are allpass and the linear delay reads have gains
 * at most 1, so the loops are stable for any decay (|g| < 1).
 *
 * Cost per sample, per section: 1 multiply and 2 adds (integer stretch) or
 * 2 and 3 (fractional), plus about 50 operations of filters, drip and delay
 * reads: about 350 to 450 multiplies at the defaults (M_lf 100, M_hf 200).
 * M_hf = 0 (and fewer low sections) is the lite tank.
 *
 * Downsampled low branch (createDownsampled()): the low-chirp loop runs at
 * fi = 4 fc, where the stretch is exactly 2 (1 multiply per section). fi is
 * fs q / p, the ratio nearest fs / (4 fc) with q <= 16, so setFc() lands
 * within about 1% of the request (4307.7 Hz for 4300; 3000 and 5000 Hz
 * exact). A SpringTankResampler takes the drip's output down to fi and the
 * loop's output back up; the lowpass at fc stays at fs, or runs at fi
 * before the resampler (setInternalLowpass(), a third of its cost at
 * 4000 Hz, a slightly different response near fc). The chirp is the
 * full-rate formula's for the fc in use, without the fractional stretch's
 * error. The loop's delay line is read through a SpringTankSincRead, flat
 * up to fc while the delay moves, so the loop stays allpass: no crossover
 * notch, and no loss per pass (the full-rate linear read loses up to
 * 0.35 dB at fc, 0.2 dB at a 56 ms period, so the octave at fc rings
 * shorter); setReadLoss() puts that loss back. The output reads a second
 * tap of the line, nearer by the resampler's latency, so the first arrival
 * still comes one period after the input; the two reads share their
 * weights. Per fs sample the 100-section cascade costs 100 fi / fs
 * multiplies (36 at 4300 Hz) instead of 200, the resampler about 25
 * multiply-adds (19 at an integer ratio, 4000 Hz at 48 kHz) and the two
 * sinc reads about 9. Its line holds
 * maxPeriod fs / 2 samples: fc runs from minFc to fs / 8.
 *
 * Wide-band crossover form (create()'s or createDownsampled()'s crossover
 * argument): the wide-band cascade becomes a SpringTankCrossover, Parker
 * 2011's C_hf: M_hf / 2 sections of stretch 2 below fs / 4, a delay and an
 * allpass above, about M_hf / 2 + 9 multiplies instead of M_hf. Its chirp
 * is the full model's compressed twice in frequency (up to 31% less group
 * delay at 2 to 4 kHz with the defaults, so those octaves of the wide-band
 * series decay up to 30% faster), and the crossover dips up to 0.9 dB per
 * pass either side of fs / 4.
 *
 * Parker 2011's cheaper low branch (chirp straightening above a crossover
 * at fc / 2, run at fs / 4) is not used: its upper-band chirp is the
 * full-rate one compressed twice towards fc, up to 68% off it at
 * a 0.75, and the straight band below fc / 2 is up to 30% off.
 *
 * Memory: the cascades, then the two delay lines (create() order, so the
 * cascades land in fast memory): 4 (M_lf + 1)(P + 1) bytes, P the power of
 * two at or above ceil(fs / (2 minFc)) + 1, and 12 (M_hf + 1) bytes; then
 * 4 maxPeriod fs and 4 maxPeriod fs / 2.3 bytes, rounded up to powers of
 * two. Downsampled: 20 (M_lf + 1) bytes of low cascade, the resampler's
 * kernel (192 fs / minFc + 4 bytes, 4.6 KB at 2000 Hz) and histories
 * (1.5 KB at 2000 Hz), the sinc reader's table (4 KB), and a low line of
 * 2 maxPeriod fs bytes (rounded up to a power of two). The crossover form: 20 (M_hf / 2 + 1) bytes of
 * cascade and 4 bytes per sample of its delay (the power of two above
 * M_hf + 8), for the 12 (M_hf + 1) of the stretch-1 cascade.
 */
class SpringTank {
public:
  static constexpr size_t CHUNK = 32;
  static constexpr float HIGH_PERIOD_RATIO = 2.3f;
  static constexpr float HIGH_DECAY = 2.5f;
  static constexpr float DRIP_HZ = 1000;
  static constexpr float GLIDE = 0.05f;
  static constexpr size_t LOWPASS_STAGES = 4;

  static constexpr float MAX_RATIO = 0.5f; // the downsampled branch's highest fi / fs

private:
  typedef DelayLine<LINEAR_INTERPOLATION> Line;
  typedef DelayLine<NO_INTERPOLATION> FineLine;

  struct Branch {
    StretchedAllpassCascade* cascade;
    Line* line;
    RandomLFO* lfo;
    DelayTime delay;  // where the current chunk's read ends
    float base;       // the gliding delay without modulation, samples
    float target;     // where base glides to
    float gain;
  };

  float sr;
  Branch low, high;
  BiquadFilter* lowpass;
  float fc;
  float period;
  float decay;
  float drip;
  float highLevel;
  float depth;
  float rate;
  float dripLp;
  float dripCoefficient;
  float glide;
  size_t lfoChunk;
  // the downsampled low branch: NULL and 1 at full rate
  SpringTankResampler* resampler;
  FineLine* fine;
  SpringTankSincRead* sinc;
  float ratio;   // fi / fs
  float minFc;
  // the downsampled loop's per-pass loss (setReadLoss()): [b, 1 - 2 b, b]
  bool readLoss;
  float lossB;
  float loss1, loss2;
  // the wide-band branch's crossover form, or NULL
  SpringTankCrossover* crossover;
  // the downsampled branch's lowpass runs at fi (setInternalLowpass())
  bool internalLowpass;

  float shortestDelay() const {
    return CHUNK + depth + Line::min_delay + 1;
  }

  /**
   * The mean of f (1 - f), f the fraction of the full-rate line's delay,
   * as the modulation moves it evenly over +-depth
   */
  float fullRateFraction() const;

  /** The integral of f (1 - f) from 0 to x, f = x - floor(x) */
  static float fractionIntegral(float x);

  void configureDownsampled();

  void configureBranch(Branch& b, float seconds, float dcDelay);

  void configureLowpass();

  void configure();

  void processBranch(Branch& b, const float* x, float* y, size_t n, SpringTankCrossover* xo = NULL);

  /** processBranch() for the downsampled low branch: m internal samples, y the output tap */
  void processDownsampled(const float* x, float* y, size_t m);

public:
  /**
   * A downsampled low branch takes lowLine NULL, its line as fine, a
   * resampler and a sinc reader; the full-rate one those NULL
   */
  SpringTank(float sr, StretchedAllpassCascade* lowCascade, Line* lowLine,
             StretchedAllpassCascade* highCascade, Line* highLine, BiquadFilter* lowpass,
             SpringTankResampler* resampler = NULL, FineLine* fine = NULL,
             SpringTankSincRead* sinc = NULL, float minFc = 2000,
             SpringTankCrossover* crossover = NULL);

  /**
   * Transition frequency fc (Hz), the spring's tension: the low chirps'
   * group delay peaks here. Sets the stretch fs / (2 fc), at least
   * 1.5, at most create()'s, and the lowpass. A downsampled branch sets
   * its rate fi to the nearest fs q / p to 4 fc, with fc from
   * createDownsampled()'s minFc to fs / 8; a new rate clears the
   * resampler, a click, and replays the loop at the new rate.
   */
  void setFc(float hz);

  /** The transition frequency in use (fs / (2 k)) */
  float getFc() const {
    return fc;
  }

  /** The low chirps' DC period (seconds, not negative): two traversals of the spring */
  void setPeriod(float seconds){
    // a negative period would make the loop gain, 10^(-3 period / decay), more than 1
    period = std::max(seconds, 0.0f);
    configure();
  }

  float getPeriod() const {
    return period;
  }

  /** The low chirps' DC T60, seconds */
  void setDecay(float t60){
    decay = std::max(t60, 0.01f);
    configure();
  }

  float getDecay() const {
    return decay;
  }

  /** Low branch dispersion: its cascade coefficient a_lf, in (0, 1) */
  void setDispersion(float a){
    low.cascade->setCoefficient(a);
    configure();
  }

  float getDispersion() const {
    return low.cascade->getCoefficient();
  }

  /** Wide-band branch dispersion: its coefficient a_hf, in (-1, 0) */
  void setHighDispersion(float a);

  void setDrip(float value){
    drip = std::min(std::max(value, 0.0f), 1.0f);
  }

  float getDrip() const {
    return drip;
  }

  /** Gain of the wide-band chirps at the output */
  void setHighLevel(float gain){
    highLevel = gain;
  }

  float getHighLevel() const {
    return highLevel;
  }

  /** Delay modulation: depth in samples, knot rate in Hz */
  void setModulation(float samples, float hz);

  float getModulationDepth() const {
    return depth;
  }

  float getModulationRate() const {
    return rate;
  }

  /** The feedback gains: low and wide-band branch */
  float getFeedback() const {
    return low.gain;
  }

  float getHighFeedback() const {
    return high.gain;
  }

  /** Delay line lengths, without modulation, after the glide, fs samples */
  float getDelay() const {
    return resampler ? low.target / ratio : low.target;
  }

  /** The low branch's rate fi / fs: q / p downsampled, else 1 */
  float getRatio() const {
    return ratio;
  }

  /** The downsampled branch's resampler, or NULL */
  SpringTankResampler* getResampler(){
    return resampler;
  }

  float getHighDelay() const {
    return high.target;
  }

  StretchedAllpassCascade* getCascade(){
    return low.cascade;
  }

  /** The wide-band cascade (the crossover's, if any) */
  StretchedAllpassCascade* getHighCascade(){
    return high.cascade;
  }

  /** The wide-band branch's crossover form, or NULL */
  SpringTankCrossover* getHighCrossover(){
    return crossover;
  }

  /**
   * The downsampled loop's per-pass loss (off by default; no effect at full
   * rate): a linear-phase filter [b, 1 - 2 b, b] at fi in the loop, b set
   * so that its loss at fc is the full-rate linear read's, 1 - 2 f (1 - f)
   * (1 - cos w) in power, f (1 - f) averaged over the fractions the
   * modulation sweeps, as if evenly (f the full-rate line's at depth 0).
   * Below fc it follows the read's loss within 5.5% of the loss at fc (at
   * 4300 Hz and f (1 - f) = 1/6, 0.229 dB at fc, within 0.012 dB). The
   * modulated read's actual loss also depends on how the LFO dwells; at the
   * defaults each octave's T60 to 4 kHz is within 1% of the full-rate tank's.
   * Costs 2 multiplies per fi sample; the line is one sample shorter.
   */
  void setReadLoss(bool on);

  bool getReadLoss() const {
    return readLoss;
  }

  /**
   * The downsampled branch's lowpass at fi, on the loop's output tap
   * before the resampler's up(), rather than at fs after it (off by
   * default; no effect at full rate): q / p of its cost (a third at
   * 4000 Hz). It is the bilinear Butterworth at fc = fi / 4 rather than at
   * fc of fs: the same -3 dB at fc, less loss below (0.33 dB at 0.9 fc
   * for 0.70 at fs = 12 fc), steeper above, with no response from fi / 2
   * up, where the fs lowpass leaves -48 dB at 2 fc. A change clears the
   * lowpass's state.
   */
  void setInternalLowpass(bool on);

  bool getInternalLowpass() const {
    return internalLowpass;
  }

  /** The loss filter's b (0 with the loss off) */
  float getReadLossCoefficient() const {
    return readLoss ? lossB : 0;
  }

  /** Clears the state and jumps the delays to their targets */
  void reset();

  /** out may be in */
  void process(const float* in, float* out, size_t len);

  void process(FloatArray input, FloatArray output){
    process(input.getData(), output.getData(), std::min(input.getSize(), output.getSize()));
  }

  /**
   * lowSections and highSections: M_lf and M_hf (0 leaves the wide-band
   * branch out); minFc, the lowest transition frequency setFc() reaches;
   * maxPeriod, the longest period, seconds; crossover, the wide-band
   * branch in its crossover form (see above).
   */
  static SpringTank* create(float sr, size_t lowSections = 100, size_t highSections = 200,
                            float minFc = 2000, float maxPeriod = 0.1f, bool crossover = false);

  /**
   * The tank with the downsampled low branch (see above); the arguments as
   * create()'s, minFc at least fs / 64
   */
  static SpringTank* createDownsampled(float sr, size_t lowSections = 100, size_t highSections = 200,
                                       float minFc = 2000, float maxPeriod = 0.1f,
                                       bool crossover = false);

  static void createHigh(size_t sections, bool crossover, StretchedAllpassCascade*& hc,
                         SpringTankCrossover*& xo);

  static void destroy(SpringTank* obj);
};

#endif // __SpringTank_h__
