#ifndef __Folder259_h__
#define __Folder259_h__

#include "owlmath.h"
#include "SignalProcessor.h"

/**
 * The Buchla 259 wavefolder after Esqueda, Pontynen, Valimaki & Parker
 * (DAFx-17): five folding cells in parallel with a direct path, then a
 * one-pole lowpass at 1 / (2 pi RF2 C) = 1326.3 Hz, the circuit's fixed
 * tone control.
 *
 * The static map is the circuit's (the paper's eqs. 9-11), taken from its
 * Table 1 resistors rather than the printed four-digit coefficients of
 * eqs. 13-18, which are up to 20 mV off at 10 V. Cell k is an inverting
 * stage, R_k,1 in, R_k,2 in feedback, whose - input also feeds a summer's
 * virtual ground through R_k,3: it gives nothing until its op-amp reaches
 * the 6 V rail, at |Vin| = t_k = 6 R_k,1 / R_k,2, and then
 * RF2 (Vin - t_k sgn Vin) / (R_k,1 R_k,3 G_k), G_k the three conductances'
 * sum, into the output. Cells 1-3 (into the upper summer) subtract, cells
 * 4-5 and the direct path RF2 / R6,3 = 5 (through the lower one, unity
 * since RF1 = R7) add:
 *
 *   Vout' = 5 Vin + sum_k w_k (Vin - t_k clip(Vin / t_k))
 *
 *   t_k = 0.6, 2.994, 5.46, 1.8, 4.08 V
 *   w_k = -10.000, -10.466, -6.062, 10.135, 9.721
 *
 * so Vout' = SLOPE Vin - sum_k w_k t_k clip(Vin / t_k), SLOPE = 5 + sum_k
 * w_k = -1.672, the slope past the last threshold. The map is odd,
 * piecewise linear, 5 V/V at zero, with folds at 0.6, 1.8, 2.994, 4.08
 * and 5.46 V and peaks of 3.0, -3.0, 3.13, -2.66 and 3.40 V there.
 *
 * Antialiasing is ADAA, exact for this map, of order 1 or 2 (setOrder;
 * 2 the default). Order 1: the mean of Vout' over the segment from
 * Vin[n-1] to Vin[n], with each cell written as order 2's below: per side,
 * the cells whose threshold is under the segment are linear over it (a
 * multiply-add from running sums over the sorted thresholds), those over
 * it give nothing, and each it straddles adds (hi - t_k)^2 / (2 (hi - lo))
 * as hi - t_k times a ratio within [0, 1]: no ill-conditioning at short
 * steps; half a sample of delay and the |cos(pi f / fs)| lowpass. The
 * plain map is the same mean over a segment of no length. Order 2 (Bilbao, Esqueda, Parker & Valimaki
 * 2017): twice the second divided difference of the second antiderivative
 * over Vin[n], Vin[n-1], Vin[n-2], which is Vout' averaged under the
 * triangular density from the least of the three to the greatest, peaked
 * at the middle one. With each cell written w_k ((Vin - t_k)+ - (-Vin -
 * t_k)+) and the direct path 5 Vin, that is 5 times the three's mean plus
 * each cell's truncated mean under the triangle, in closed form, as ratios
 * within [0, 1]: exact for any spacing, coincident points included, with
 * no fallback. Its kernel, a triangle, falls as sinc^2 where order 1's
 * box falls as sinc: 6 dB an octave more over the band the aliases land
 * in. It adds a sample of delay and the (1 + 2 cos(2 pi f / fs)) / 3
 * lowpass (-1.3 dB at fs / 9.6, so best at twice the rate or more).
 * setAntialiasing(false) gives the plain map.
 *
 * Oversampling (setOversample, 2 the default): the fold and the tone pole
 * run at twice the rate, between a halfband interpolator and decimator
 * (one linear-phase Kaiser-windowed halfband, beta 6, 39 taps of which 21
 * are not zero: -0.11 dB at 20 kHz, -79 dB from 32 kHz at 48 kHz). The
 * defaults, order 2 at twice the rate, are the setting that meets the
 * circuit's figures at full drive (aliases
 * under -60 dB A-weighted on every octave from 110 to 1760 Hz at 10 V,
 * where order 1 at the rate is -32 dB at 1760 Hz). The latency,
 * getLatency(), is then 2 HB_TAPS - 1.5 samples plus ADAA's delay at the
 * doubled rate: 19 at order 2. A design that runs BuchlaWavefolder at a multiple
 * of its rate already sets 1.
 *
 * Input and output: Vin = drive x, so drive is the volts a unit input
 * reaches (from 0.6, the first fold, to about 10 for the deepest folding);
 * the output is Vout' / 5, unity gain at zero, and within +-1 for |Vin| up
 * to 10.4 (oversampled, the interpolator's overshoot between samples and
 * the decimator's ringing can take full-scale noise past that). The
 * previous Vin is kept, not the previous x, so a drive change is part of
 * the next segment and needs no smoothing for ADAA's sake.
 * setTone(false) bypasses the tone pole (a TPT one-pole, unity at DC).
 *
 * Cost per sample: order 1, per side a compare for each threshold under
 * the segment, a multiply-add, and one division if it straddles any;
 * order 2, a sort of three, a compare for each threshold under the
 * greatest |Vin| of the three, and two divisions for each the three
 * straddle; plus the pole; oversampled, twice that and the two halfbands
 * (21 multiplies). On the host (tools/bench/BuchlaWavefolderBench.cpp, block 32,
 * a 1 kHz sine at drives 0.5, 3 and 10 V): at the rate, order 2 6 to 8 ns
 * a sample, order 1 4 to 6, the plain fold 4 to 6; at twice the rate
 * (the defaults) order 2 17 to 24, order 1 16 to 21, plain 14 to 20. Single channel; nothing is allocated outside
 * create(); any memory placement.
 */
class BuchlaWavefolder : public SignalProcessor {
public:
  static constexpr int CELLS = 5;
  // the summers' parts (ohms, farads) and the cell op-amps' rail (V)
  static constexpr double RF2 = 1.2e6, C_TONE = 100e-12, R63 = 240e3, RAIL = 6.0;
  static constexpr float TONE_HZ = (float)(1.0 / (2.0 * M_PI * RF2 * C_TONE));
  static constexpr float OUTPUT_GAIN = 0.2f;
  // the halfband's nonzero taps on one side of its centre (0.5), nearest
  // first: odd offsets 1, 3, ..., 2 HB_TAPS - 1, summing to 0.25
  static constexpr int HB_TAPS = 10;
  static constexpr float HB[HB_TAPS] = {
    3.159119960e-01f, -9.906878206e-02f, 5.251087362e-02f, -3.098618462e-02f, 1.848745561e-02f,
    -1.064907027e-02f, 5.707912433e-03f, -2.717897827e-03f, 1.052878639e-03f, -2.491814906e-04f};

  BuchlaWavefolder(float sampleRate = 48000.0f){
    setSampleRate(sampleRate);
    reset();
  }

  void setSampleRate(float sr){
    sampleRate = sr;
    float g = tanf((float)M_PI * TONE_HZ / (sr * oversample));
    toneG = g / (1.0f + g);
  }

  /** 1 or 2 (default): the fold and the tone pole at that multiple of the
   *  rate. A change clears the state. */
  void setOversample(int n){
    n = n == 2 ? 2 : 1;
    if(n != oversample){
      oversample = n;
      setSampleRate(sampleRate);
      reset();
    }
  }
  int getOversample() const {
    return oversample;
  }

  /** The delay of the output, samples at the block's rate: ADAA's, and with
   *  oversampling the halfbands' */
  float getLatency() const {
    float adaaDelay = !adaa ? 0.0f : order == 2 ? 1.0f : 0.5f;
    return oversample == 2 ? 2 * HB_TAPS - 1.5f + 0.5f * adaaDelay : adaaDelay;
  }

  /** Volts per unit input */
  void setDrive(float d){
    drive = d;
  }
  float getDrive() const {
    return drive;
  }

  /** The 1326 Hz output pole on (default) or bypassed */
  void setTone(bool on){
    tone = on;
  }
  bool getTone() const {
    return tone;
  }

  /** ADAA on (default) or off (the plain map at Vin[n]) */
  void setAntialiasing(bool on){
    adaa = on;
  }
  bool getAntialiasing() const {
    return adaa;
  }

  /** ADAA order, 1 or 2 (default) */
  void setOrder(int n){
    order = n == 2 ? 2 : 1;
  }
  int getOrder() const {
    return order;
  }

  void reset(){
    v1 = v2 = 0.0f;
    toneState = 0.0f;
    for(int i = 0; i < 2 * UP_LEN; ++i)
      upRing[i] = 0.0f;
    for(int i = 0; i < 2 * DOWN_LEN; ++i)
      downRing[i] = 0.0f;
    upPos = downPos = 0;
  }

  /** The circuit's map Vout'(Vin), volts: the mean over a segment of no
   *  length, so the two agree bit for bit at a held input */
  static float fold(float v){
    return foldMean(v, v);
  }

  /** sum_k w_k E[(X - t_k)+], X uniform on lo <= hi with mean mid: the
   *  cells' positive side over the segment */
  static float rampsAbove(float lo, float hi, float mid){
    // thresholds at or under lo are linear there, those at or over hi are 0
    int j = 0;
    while(j < CELLS && TS[j] <= lo)
      ++j;
    float y = mid * WS_SUM[j] - WTS_SUM[j];
    if(j < CELLS && TS[j] < hi){
      // one inside, (hi - t)^2 / (2 (hi - lo)), as hi - t times a ratio
      // within [0, 1]: no precision lost to a short segment
      float inv = 1.0f / (hi - lo);
      do{
        float r = hi - TS[j];
        y += WS[j] * (0.5f * r * (r * inv));
        ++j;
      }while(j < CELLS && TS[j] < hi);
    }
    return y;
  }

  /** The mean of Vout' over the segment from b to a, volts */
  static float foldMean(float a, float b){
    float lo = a < b ? a : b, hi = a < b ? b : a;
    float mid = 0.5f * (a + b);
    // summed so that negating the inputs negates it exactly
    float up = hi > TS[0] ? rampsAbove(lo, hi, mid) : 0.0f;
    float down = lo < -TS[0] ? rampsAbove(-hi, -lo, -mid) : 0.0f;
    return DIRECT * mid + (up - down);
  }

  /** E[(T - k)+] for T triangular on a <= m <= c with mean mu, k within
   *  (a, c) */
  static float tail(float a, float m, float c, float mu, float k){
    // each ratio is within [0, 1], so a vanishing width costs no precision
    if(k >= m){
      float r = c - k;
      return r * (r / (c - m)) * (r / (c - a)) * (1.0f / 3.0f);
    }
    float r = k - a;
    return mu - k + r * (r / (m - a)) * (r / (c - a)) * (1.0f / 3.0f);
  }

  /** sum_k w_k E[(T - t_k)+], T triangular on a <= m <= c with mean mu:
   *  the cells' positive side under the hat density */
  static float cellsAbove(float a, float m, float c, float mu){
    // thresholds at or under a are linear there, those at or over c are 0
    int j = 0;
    while(j < CELLS && TS[j] <= a)
      ++j;
    float y = mu * WS_SUM[j] - WTS_SUM[j];
    for(; j < CELLS && TS[j] < c; ++j)
      y += WS[j] * tail(a, m, c, mu, TS[j]);
    return y;
  }

  /** The second-order ADAA value for the inputs a, b, c (newest first),
   *  volts: Vout' averaged under the hat density on the three points */
  static float foldMean2(float a, float b, float c){
    float lo = a, mid = b, hi = c;
    if(lo > mid){ float t = lo; lo = mid; mid = t; }
    if(mid > hi){ float t = mid; mid = hi; hi = t; }
    if(lo > mid){ float t = lo; lo = mid; mid = t; }
    // summed so that negating the inputs negates it exactly
    float mu = ((lo + hi) + mid) * (1.0f / 3.0f);
    float up = hi > TS[0] ? cellsAbove(lo, mid, hi, mu) : 0.0f;
    float down = lo < -TS[0] ? cellsAbove(-hi, -mid, -lo, -mu) : 0.0f;
    return DIRECT * mu + (up - down);
  }

  /** The static curve at the current drive, before the tone pole */
  float shape(float x) const {
    return OUTPUT_GAIN * fold(drive * x);
  }

  float process(float x){
    return processVolts(drive * x);
  }

  void process(FloatArray input, FloatArray output){
    process(input.getData(), output.getData(), std::min(input.getSize(), output.getSize()));
  }

  void process(const float* input, float* output, size_t len){
    processBlock(input, output, drive, len);
  }

  /** With the drive given per sample (the stored drive is left as it is) */
  void process(const float* input, float* output, const float* driveIn, size_t len){
    processBlock(input, output, driveIn, len);
  }

  static BuchlaWavefolder* create(float sampleRate = 48000.0f){
    return new BuchlaWavefolder(sampleRate);
  }

  static void destroy(BuchlaWavefolder* obj){
    delete obj;
  }

  // the cells' resistors (Table 1, ohms) and the sign of their path to the
  // output
  static constexpr double R1[CELLS] = {10e3, 49.9e3, 91e3, 30e3, 68e3};
  static constexpr double R2 = 100e3;
  static constexpr double R3[CELLS] = {100e3, 43.2e3, 56e3, 68e3, 33e3};
  static constexpr double SIGN[CELLS] = {-1, -1, -1, 1, 1};
  // the cells' thresholds (V) and mix gains (V/V past the threshold)
  static constexpr float T[CELLS] = {
    (float)(RAIL * R1[0] / R2), (float)(RAIL * R1[1] / R2), (float)(RAIL * R1[2] / R2),
    (float)(RAIL * R1[3] / R2), (float)(RAIL * R1[4] / R2)};
  static constexpr float W[CELLS] = {
    (float)(SIGN[0] * RF2 / (R1[0] * R3[0] * (1 / R1[0] + 1 / R2 + 1 / R3[0]))),
    (float)(SIGN[1] * RF2 / (R1[1] * R3[1] * (1 / R1[1] + 1 / R2 + 1 / R3[1]))),
    (float)(SIGN[2] * RF2 / (R1[2] * R3[2] * (1 / R1[2] + 1 / R2 + 1 / R3[2]))),
    (float)(SIGN[3] * RF2 / (R1[3] * R3[3] * (1 / R1[3] + 1 / R2 + 1 / R3[3]))),
    (float)(SIGN[4] * RF2 / (R1[4] * R3[4] * (1 / R1[4] + 1 / R2 + 1 / R3[4])))};
  static constexpr float DIRECT = (float)(RF2 / R63);
  static constexpr float SLOPE = DIRECT + W[0] + W[1] + W[2] + W[3] + W[4];
  // the cells in ascending threshold order, and the sums of w and w t over
  // the first j of them
  static constexpr float TS[CELLS] = {T[0], T[3], T[1], T[4], T[2]};
  static constexpr float WS[CELLS] = {W[0], W[3], W[1], W[4], W[2]};
  static constexpr float WS_SUM[CELLS + 1] = {
    0.0f, WS[0], WS[0] + WS[1], WS[0] + WS[1] + WS[2], WS[0] + WS[1] + WS[2] + WS[3],
    WS[0] + WS[1] + WS[2] + WS[3] + WS[4]};
  static constexpr float WTS_SUM[CELLS + 1] = {
    0.0f, WS[0] * TS[0], WS[0] * TS[0] + WS[1] * TS[1],
    WS[0] * TS[0] + WS[1] * TS[1] + WS[2] * TS[2],
    WS[0] * TS[0] + WS[1] * TS[1] + WS[2] * TS[2] + WS[3] * TS[3],
    WS[0] * TS[0] + WS[1] * TS[1] + WS[2] * TS[2] + WS[3] * TS[3] + WS[4] * TS[4]};

private:
  // the interpolator's inputs and the decimator's, each history kept twice
  // over so the newest UP_LEN (DOWN_LEN) are contiguous from upPos (downPos)
  static constexpr int UP_LEN = 2 * HB_TAPS;
  static constexpr int DOWN_LEN = 4 * HB_TAPS - 1;
  float sampleRate = 48000.0f;
  float drive = 1.0f;
  bool adaa = true;
  bool tone = true;
  int order = 2;
  int oversample = 2;
  float v1 = 0.0f, v2 = 0.0f;
  float toneG = 0.0f;
  float toneState = 0.0f;
  float upRing[2 * UP_LEN];
  float downRing[2 * DOWN_LEN];
  int upPos = 0, downPos = 0;

  float processVolts(float v){
    return oversample == 2 ? processTwice(v) : processAtRate(v);
  }

  // The block loops are out of line, one call a block: with the oversample
  // branch and the two loops inlined into a caller's loop, or the branch
  // taken in each sample's call, a design's voices running the folder at
  // the rate cost about 2 % more on the host while the core's other thread
  // was busy than with the at-rate loop alone.
  __attribute__((noinline)) void processBlock(const float* input, float* output, float d, size_t len){
    if(oversample == 2){
      for(size_t i = 0; i < len; ++i)
        output[i] = processTwice(d * input[i]);
    }else{
      for(size_t i = 0; i < len; ++i)
        output[i] = processAtRate(d * input[i]);
    }
  }

  __attribute__((noinline)) void processBlock(const float* input, float* output, const float* driveIn, size_t len){
    if(oversample == 2){
      for(size_t i = 0; i < len; ++i)
        output[i] = processTwice(driveIn[i] * input[i]);
    }else{
      for(size_t i = 0; i < len; ++i)
        output[i] = processAtRate(driveIn[i] * input[i]);
    }
  }

  static void push(float* ring, int len, int& pos, float v){
    pos = pos == 0 ? len - 1 : pos - 1;
    ring[pos] = ring[pos + len] = v;
  }

  // out of line, so the block loops at the rate are as they would be
  // without it
  __attribute__((noinline)) float processTwice(float v){
    push(upRing, UP_LEN, upPos, v);
    // x[n - k] at u[k]; the new samples fall midway between x[n - HB_TAPS]
    // and x[n - HB_TAPS + 1], then on x[n - HB_TAPS + 1]
    const float* u = upRing + upPos;
    float mid = 0.0f;
    for(int k = 0; k < HB_TAPS; ++k)
      mid += HB[k] * (u[HB_TAPS - 1 - k] + u[HB_TAPS + k]);
    push(downRing, DOWN_LEN, downPos, processAtRate(2.0f * mid));
    push(downRing, DOWN_LEN, downPos, processAtRate(u[HB_TAPS - 1]));
    // y[m - k] at d[k], m the newest at twice the rate; centred on d[2 HB_TAPS - 1]
    const float* d = downRing + downPos;
    float y = 0.5f * d[2 * HB_TAPS - 1];
    for(int k = 0; k < HB_TAPS; ++k)
      y += HB[k] * (d[2 * HB_TAPS - 2 - 2 * k] + d[2 * HB_TAPS + 2 * k]);
    return y;
  }

  // out of line: one copy for the block loops and processTwice, which GCC
  // would otherwise inline into some of them
  __attribute__((noinline)) float processAtRate(float v){
    // the plain map is the mean over no length: one foldMean in the code
    float y = OUTPUT_GAIN * (adaa && order == 2 ? foldMean2(v, v1, v2) : foldMean(v, adaa ? v1 : v));
    v2 = v1;
    v1 = v;
    if(tone){
      float u = toneG * (y - toneState);
      y = u + toneState;
      toneState = y + u;
    }
    return y;
  }
};

#endif // __Folder259_h__
