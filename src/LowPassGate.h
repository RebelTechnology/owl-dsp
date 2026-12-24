#ifndef __LowPassGate_h__
#define __LowPassGate_h__

#include <string.h>
#include "owlmath.h"
#include "SignalProcessor.h"

/**
 * The audio path of a 292-style low-pass gate at the circuit's values
 * (Parker and D'Angelo, DAFx-13, Fig. 1 and Table 1, ideas only):
 * the input through a photoresistor cell Rf to vx, 220 pF to ground; a
 * second cell from vx to vp, 1 nF and R-alpha to ground; vp buffered to the
 * output; in the Lowpass column 4.7 nF from vx back to the output. Its
 * nodal solution is all-pole, second order,
 *
 *   H(s) = G^2 / (C1 C23 s^2 + (2 C1 G + C23 (G + Ga) - C3 G) s + G (G + 2 Ga))
 *
 * with G = 1 / Rf, Ga = 1 / R-alpha, C23 = C2 + C3: DC gain R-alpha /
 * (R-alpha + 2 Rf). Each cell is eq. 39's fit to the vactrol's LED
 * current, Rf = 3.464 / I^1.4 + 1136.212 ohm, the current at least 10 uA;
 * the light is that current over 40 mA (If,max), so the light 1 is a cell
 * of 1450 ohm.
 *
 * The filter is a trapezoidal state-variable filter (Simper's form) at
 * twice the sample rate between polyphase IIR halfbands (TransistorLadderFilter's:
 * flat to 20.2 kHz at 48 kHz), its poles the analog ones mapped by
 * z = e^(sT) (so the SVF's g and k are taken from tanh(p T / 2) of the
 * poles p), its low, band and high outputs mixed to match |H| at DC, at
 * the doubled rate's Nyquist and at 20 kHz: the bilinear map alone would
 * put the circuit's poles, above 50 kHz when bright, too low. Against an
 * ngspice run of the circuit, 20 Hz to 20 kHz, within 0.05 dB at every
 * light in every column.
 *
 * The coefficients are taken from the light once in UPDATE samples and
 * ramped to over the next UPDATE (the light moves over milliseconds), or at
 * once by setLight(). T is float in a patch; double only for the fp32
 * reference.
 */
template<typename T>
class LowPassGateCircuit {
public:
  enum Column {
    BOTH_COLUMN,
    VCA_COLUMN,
    LOWPASS_COLUMN
  };
  static constexpr int UPDATE = 16;
  static constexpr double C1 = 1e-9, C2 = 220e-12, C3 = 4.7e-9;
  static constexpr double R_ALPHA = 5e6, R_ALPHA_VCA = 5e3;
  static constexpr double RF_A = 3.464, RF_B = 1136.212;
  static constexpr double I_MAX = 40e-3, I_MIN = 10e-6;
  static constexpr double MATCH_HZ = 20000;

  LowPassGateCircuit(float sr = 48000){
    setSampleRate(sr);
  }

  void setSampleRate(float sr){
    rate = 2 * (double)sr;
    setColumn(column);
  }

  void setColumn(Column c){
    column = c;
    // s scaled by h = 1 / (2 rate), half the doubled rate's period
    double h = 0.5 / rate;
    double c3 = column == LOWPASS_COLUMN ? C3 : 0;
    double c23 = C2 + c3;
    double ga = 1 / (column == VCA_COLUMN ? R_ALPHA_VCA : R_ALPHA);
    kb1 = (T)(h * (2 / c23 + 1 / C1 - c3 / (C1 * c23)));
    kb0 = (T)(h * ga / C1);
    kg = (T)(h * h / (C1 * c23));
    ga2 = (T)(2 * ga);
    double wm = 2 * M_PI * std::min(MATCH_HZ, 0.21 * rate) * h;
    matchW = (T)wm;
    matchOmega = (T)tanf(wm);
    setLight(light);
  }
  Column getColumn() const {
    return column;
  }

  /** A cell's resistance (ohm) at a light, 0..1 (eq. 39) */
  static T resistance(T light){
    T i = std::max(light, (T)(I_MIN / I_MAX)) * (T)I_MAX;
    return (T)RF_A * cexp((T)-1.4 * clog(i)) + (T)RF_B;
  }

  /** The coefficients at a light, 0..1, at once */
  void setLight(T value){
    light = value;
    design(value, c);
    for(int i = 0; i < NC; ++i)
      dc[i] = 0;
    count = UPDATE;
  }

  /** Cleared: the filter and halfbands at rest, the coefficients at the last light */
  void reset(){
    s1 = s2 = 0;
    for(int i = 0; i <= HB_SECTIONS; ++i)
      upEven[i] = upOdd[i] = downEven[i] = downOdd[i] = 0;
    held = 0;
    setLight(light);
  }

  /** One sample at the light, 0..1 */
  T process(T x, T value){
    if(--count < 0){
      light = value;
      T target[NC];
      design(value, target);
      for(int i = 0; i < NC; ++i)
        dc[i] = (target[i] - c[i]) * (T)(1.0 / UPDATE);
      count = UPDATE - 1;
    }
    for(int i = 0; i < NC; ++i)
      c[i] += dc[i];
    T even = allpass(HB_EVEN, upEven, x), odd = allpass(HB_ODD, upOdd, x);
    even = svf(even);
    odd = svf(odd);
    T out = (T)0.5 * (allpass(HB_EVEN, downEven, even) + allpass(HB_ODD, downOdd, held));
    held = odd;
    return out;
  }

private:
  // a1, a2, a3, k and the low, band and high mix
  enum { A1, A2, A3, KK, ML, MB, MH, NC };
  static constexpr int HB_SECTIONS = 3;
  static constexpr T HB_EVEN[HB_SECTIONS] = {(T)0.068204076, (T)0.448676236, (T)0.799997564};
  static constexpr T HB_ODD[HB_SECTIONS] = {(T)0.240270358, (T)0.641122367, (T)0.934482236};

  double rate;
  Column column = BOTH_COLUMN;
  T kb1, kb0, kg, ga2, matchW, matchOmega;
  T light = 0;
  T c[NC], dc[NC];
  int count = 0;
  T s1 = 0, s2 = 0;
  T upEven[HB_SECTIONS + 1] = {}, upOdd[HB_SECTIONS + 1] = {};
  T downEven[HB_SECTIONS + 1] = {}, downOdd[HB_SECTIONS + 1] = {};
  T held = 0;

  // The float exp, log and sin are the block's own: on Cortex-M OwlProgram
  // puts its table expf, logf and sinf (owlmath.h) in place of the C
  // library's, and their errors (expf's 0.5%, sinf's 2e-5) put the float
  // path 1e-3 off its double reference. expm1f, tanhf and sqrtf stay the C
  // library's there.
  static float cexp(float x){ return expExact(x); }
  static double cexp(double x){ return ::exp(x); }
  static float cexpm1(float x){ return expm1f(x); }
  static double cexpm1(double x){ return ::expm1(x); }
  static float clog(float x){ return logExact(x); }
  static double clog(double x){ return ::log(x); }
  static float csqrt(float x){ return sqrtf(x); }
  static double csqrt(double x){ return ::sqrt(x); }
  static float csin(float x){ return sinExact(x); }
  static double csin(double x){ return ::sin(x); }

  // e^x, -87 < x < 88: x = n ln 2 + r (ln 2 in Cody and Waite's two
  // parts), e^r by a degree-5 fit on |r| <= ln 2 / 2, times 2^n in the
  // exponent bits; relative error 2.5e-7 (expf's 2e-7)
  static float expExact(float x){
    float t = x * 1.44269504f;
    int n = (int)(t + (t < 0.0f ? -0.5f : 0.5f));
    float r = (x - (float)n * 0.693145751953125f) - (float)n * 1.42860677e-06f;
    float p = 1.0f + r * (0.999999642f + r * (0.499989003f + r * (0.166676626f
              + r * (0.0419150293f + r * 0.00829171669f))));
    int32_t b;
    memcpy(&b, &p, sizeof(b));
    b += n * (1 << 23);
    memcpy(&p, &b, sizeof(p));
    return p;
  }

  // log x, x a positive normal float: x = m 2^e, m in [sqrt(1/2),
  // sqrt(2)), log m = 2 atanh(s), s = (m - 1) / (m + 1), by its series to
  // s^9 (|s| <= 0.172: truncation under 1e-9), plus e ln 2
  static float logExact(float x){
    int32_t b;
    memcpy(&b, &x, sizeof(b));
    int e = ((b >> 23) & 0xff) - 127;
    b = (b & 0x007fffff) | 0x3f800000;
    float m;
    memcpy(&m, &b, sizeof(m));
    if(m > 1.41421356f){
      m *= 0.5f;
      e += 1;
    }
    float s = (m - 1.0f) / (m + 1.0f), z = s * s;
    float l = 2.0f * s * (1.0f + z * (0.333333333f + z * (0.2f + z * (0.142857143f + z * 0.111111111f))));
    return (float)e * 0.693145751953125f + ((float)e * 1.42860677e-06f + l);
  }

  // sin x, |x| < 1e5: x = n pi + r (pi in Cody and Waite's two parts),
  // |r| <= pi / 2, sin r by its series to r^11 (truncation under 6e-8),
  // negated for odd n
  static float sinExact(float x){
    float t = x * 0.318309886f;
    int n = (int)(t + (t < 0.0f ? -0.5f : 0.5f));
    float r = (x - (float)n * 3.140625f) - (float)n * 9.67653589793e-4f;
    float z = r * r;
    float s = r * (1.0f + z * (-0.166666667f + z * (8.33333333e-3f + z * (-1.98412698e-4f
              + z * (2.75573192e-6f + z * -2.50521084e-8f)))));
    return (n & 1) ? -s : s;
  }
  static float ctanh(float x){ return tanhf(x); }
  static double ctanh(double x){ return ::tanh(x); }

  static inline T allpass(const T* k, T* z, T in){
    for(int i = 0; i < HB_SECTIONS; ++i){
      T out = k[i] * (in - z[i + 1]) + z[i];
      z[i] = in;
      in = out;
    }
    z[HB_SECTIONS] = in;
    return in;
  }

  inline T svf(T x){
    T v3 = x - s2;
    T v1 = c[A1] * s1 + c[A2] * v3;
    T v2 = s2 + c[A2] * s1 + c[A3] * v3;
    s1 = 2 * v1 - s1;
    s2 = 2 * v2 - s2;
    return c[ML] * v2 + c[MB] * v1 + c[MH] * (x - c[KK] * v1 - v2);
  }

  /** |H|^2 at the scaled frequency w (rad, times h) */
  static T gain2(T K2, T beta, T gamma, T w){
    T re = gamma - w * w, im = beta * w;
    return K2 / (re * re + im * im);
  }

  void design(T value, T* out) const {
    T g1 = 1 / resistance(value);
    // H(s h) = K / (s^2 + beta s + gamma), s scaled by h
    T beta = kb1 * g1 + kb0;
    T gamma = kg * g1 * (g1 + ga2);
    T K = kg * g1 * g1;
    T disc = beta * beta - 4 * gamma;
    // S and P: the sum and product of tanh(p h) over the poles p, the
    // bilinear pre-images of e^(2 p h)
    T S, P;
    if(disc >= 0){
      T q = (T)-0.5 * (beta + csqrt(disc));
      T t1 = ctanh(q), t2 = ctanh(gamma / q);
      S = t1 + t2;
      P = t1 * t2;
    }else{
      // p h = x +- j y: tanh's sum 2 sinh x cosh x / (cosh^2 x - sin^2 y),
      // product (sinh^2 x + sin^2 y) / (cosh^2 x - sin^2 y)
      T x = (T)-0.5 * beta, y = (T)0.5 * csqrt(-disc);
      T e = cexpm1(x);
      T sx = (T)0.5 * e * (e + 2) / (e + 1);
      T cx = sx + 1 / (e + 1);
      T sy = csin(y);
      T den = cx * cx - sy * sy;
      S = 2 * sx * cx / den;
      P = (sx * sx + sy * sy) / den;
    }
    T g = csqrt(P);
    T k = -S / g;
    T K2 = K * K;
    T mL = K / gamma;
    T mH = csqrt(gain2(K2, beta, gamma, (T)(M_PI / 2)));
    T om = matchOmega, g2 = g * g;
    T dre = g2 - om * om, dim = k * g * om;
    T lh = mL * g2 - mH * om * om;
    T rhs = gain2(K2, beta, gamma, matchW) * (dre * dre + dim * dim) - lh * lh;
    T mB = csqrt(std::max(rhs, (T)0)) / (g * om);
    T a1 = 1 / (1 + g * (g + k));
    out[A1] = a1;
    out[A2] = g * a1;
    out[A3] = g * g * a1;
    out[KK] = k;
    out[ML] = mL;
    out[MB] = mB;
    out[MH] = mH;
  }
};

/**
 * A low-pass gate: a vactrol model driving a zero-delay feedback 2-pole
 * low-pass and a VCA, after the Buchla 292 (Parker and D'Angelo, A Digital
 * Model of the Buchla Lowpass-Gate, DAFx-13, ideas only).
 *
 * The vactrol is the paper's heuristic: a one-pole on the control c,
 * 0..1, whose state v, 0..1, is the light on the photoresistor. Its time
 * constant switches on the direction, the attack's while c > v and the
 * decay's otherwise (12 ms and 250 ms by default, the paper's figures for
 * the VTL5C3/2), and shortens as v rises, by 1 + depth v (depth 3 by
 * default), so it opens fast and falls away quickly from bright, then
 * slowly as it darkens:
 *
 *   dv/dt = (c - v) (1 + depth v) / tau
 *
 * Its closed forms: from v = 0 with c = 1,
 * ln((1 + depth v) / (1 - v)) = (1 + depth) t / tau_attack; with c = 0,
 * v / (1 + depth v) falls as exp(-t / tau_decay), so the gain (v) takes
 * tau_decay (ln(v0 / v1) + ln((1 + depth v1) / (1 + depth v0))) to fall
 * from v0 to v1. Each sample steps it by 1 - exp(-x), x = (1 + depth v) /
 * (tau fs) taken at the last v, by x (1 - x / 2 (1 - x / 3)) with x held
 * to 1, so time constants under (1 + depth) / fs (0.08 ms at the
 * defaults) act as that; against the closed forms the step is within 0.2%
 * of the time at the default attack, 0.004% at the default decay.
 *
 * The light sets the cutoff, fc = fmin + (fmax - fmin) v^2 (the
 * photoresistor's conductance rises faster than the light; with v
 * falling exponentially the cutoff falls exponentially to fmin), and the
 * VCA's gain, v. The 2-pole is a TPT state-variable low-pass (Zavalishin,
 * The Art of VA Filter Design) at quality Q, its cutoff prewarped per
 * sample by the [5/4] Lambert continued fraction for tan, whose division
 * is folded into the filter's own: one division a sample (VCA mode none).
 *
 * Modes, as the 292's switch:
 *   LOWPASS  the filter only, at Q set by setQ() (0.5..10, default
 *            1 / sqrt(2)), unity gain: closing to fmin it darkens but
 *            doesn't silence.
 *   VCA      the VCA only: the input times v.
 *   BOTH     the filter at Q = 0.4 (BOTH_Q: two real poles, a factor 4
 *            apart, the 292's non-coincident pair with its gentler slope)
 *            and the VCA: darkening as it falls quiet.
 *
 * The control is held, setControl(), or given per sample,
 * process(in, out, control, len); ping(level) adds a pulse of level for
 * the ping time (8 ms by default; the larger of it and the control drives
 * the vactrol), the 292's strike: with the defaults a ping of 1 peaks at
 * v = 0.77 and its gain falls 20 dB in 328 ms.
 *
 * Circuit mode, setCircuit(true), off by default: the light drives
 * LowPassGateCircuit, the 292-style audio path at the circuit's values,
 * in place of the 2-pole and VCA (setRange() and setQ() then do nothing),
 * and the mode picks its column (BOTH: R-alpha 5 Mohm; VCA: 5 kohm;
 * LOWPASS: the 4.7 nF feedback, its small peak). The light is the LED
 * current over 40 mA, and the control sets that current through
 * setCurrentMap(knee, level): linear from 0 to level at the knee, then
 * linear to 1 at control 1 (default knee 0.4, level 0.1: 4 mA at 40%,
 * where the cutoff in BOTH is near 8 kHz; the shape, two slopes either
 * side of a breakpoint, is that of the 292's current driver and zener,
 * eq. 42; its figures are ours). A ping adds its level to that current.
 * There the gate stays open and bright until the current is a few mA,
 * then darkens over five octaves losing under 2 dB (BOTH), so a strike's
 * 1 kHz tone takes about 1 s to fall 20 dB, against 0.15 s in the default
 * mode. Its cost, the filter at twice the rate between halfbands and the
 * coefficients a sixteenth of the samples, is about twice BOTH's on the
 * host.
 *
 * Single precision, nothing allocated outside create(). Host cost:
 * tools/bench/LowPassGateBench.cpp.
 */
class LowPassGate : public SignalProcessor {
public:
  enum Mode {
    LOWPASS,
    VCA,
    BOTH
  };
  static constexpr float BOTH_Q = 0.4f;
  static constexpr float MIN_Q = 0.5f;
  static constexpr float MAX_Q = 10.0f;
  static constexpr float MAX_CUTOFF_RATIO = 0.45f;
  static constexpr float MIN_CUTOFF = 5.0f;
  // below this the vactrol is dark: v is set to 0, so its decay never reaches denormals
  static constexpr float DARK = 1e-9f;

  LowPassGate(float sr = 48000): sr(sr), network(sr) {
    setRange(30, 16000);
    setCurrentMap(0.4f, 0.1f);
    updateTimes();
    setQ(M_SQRT1_2);
    reset();
  }

  void setSampleRate(float value){
    sr = value;
    setRange(fmin, fmax);
    updateTimes();
    setPingTime(pingMs);
    network.setSampleRate(sr);
  }
  float getSampleRate() const {
    return sr;
  }

  void setMode(Mode m){
    if(m != mode){
      mode = m;
      updateDamping();
      s1 = s2 = 0;
      if(circuit)
        resetNetwork();
    }
  }
  Mode getMode() const {
    return mode;
  }

  /** The circuit mode on or off (default off); either way the filter is cleared */
  void setCircuit(bool on){
    if(on != circuit){
      circuit = on;
      s1 = s2 = 0;
      if(on)
        resetNetwork();
    }
  }
  bool isCircuit() const {
    return circuit;
  }

  /**
   * The circuit mode's control-to-current map: the LED current over 40 mA
   * rises linearly from 0 to level at the control knee, then to 1 at 1
   * (knee 0.01..0.99, level 0.001..1)
   */
  void setCurrentMap(float knee, float level){
    currentKnee = std::min(std::max(knee, 0.01f), 0.99f);
    currentLevel = std::min(std::max(level, 0.001f), 1.0f);
    lowSlope = currentLevel / currentKnee;
    highSlope = (1.0f - currentLevel) / (1.0f - currentKnee);
  }
  float getCurrentKnee() const {
    return currentKnee;
  }
  float getCurrentLevel() const {
    return currentLevel;
  }
  /** The LED current over 40 mA at a control, 0..1, in the circuit mode */
  float getCurrent(float c) const {
    c = std::min(std::max(c, 0.0f), 1.0f);
    return c < currentKnee ? c * lowSlope : currentLevel + (c - currentKnee) * highSlope;
  }
  /** A cell's resistance (ohm) at the present light, in the circuit mode */
  float getResistance() const {
    return LowPassGateCircuit<float>::resistance(v);
  }

  /** Attack time constant (ms) of the vactrol, at v = 0 */
  void setAttack(float ms){
    attackMs = std::max(ms, 0.0f);
    updateTimes();
  }
  float getAttack() const {
    return attackMs;
  }

  /** Decay time constant (ms) of the vactrol, at v = 0 */
  void setDecay(float ms){
    decayMs = std::max(ms, 0.0f);
    updateTimes();
  }
  float getDecay() const {
    return decayMs;
  }

  /** How much faster the vactrol moves when bright: the rate times 1 + depth v, depth >= 0 */
  void setLevelDependence(float depth){
    this->depth = std::max(depth, 0.0f);
  }
  float getLevelDependence() const {
    return depth;
  }

  /** The cutoffs (Hz) at v = 0 and v = 1, held to 5 Hz..0.45 fs */
  void setRange(float lo, float hi){
    float top = MAX_CUTOFF_RATIO * sr;
    fmin = std::min(std::max(lo, MIN_CUTOFF), top);
    fmax = std::min(std::max(hi, fmin), top);
    w0 = (float)M_PI * fmin / sr;
    wspan = (float)M_PI * (fmax - fmin) / sr;
  }
  float getMinCutoff() const {
    return fmin;
  }
  float getMaxCutoff() const {
    return fmax;
  }

  /** The low-pass's quality in LOWPASS mode, 0.5..10 */
  void setQ(float value){
    q = std::min(std::max(value, MIN_Q), MAX_Q);
    updateDamping();
  }
  float getQ() const {
    return q;
  }

  /** The held control, 0..1 */
  void setControl(float c){
    control = std::min(std::max(c, 0.0f), 1.0f);
  }
  float getControl() const {
    return control;
  }

  /** The ping's length in ms */
  void setPingTime(float ms){
    pingMs = std::max(ms, 0.0f);
    pingSamples = (int)(pingMs * 0.001f * sr + 0.5f);
  }
  float getPingTime() const {
    return pingMs;
  }

  /** Strike: a control pulse of level (0..1) for the ping time, from the next sample */
  void ping(float level = 1){
    pingLevel = std::min(std::max(level, 0.0f), 1.0f);
    pingLeft = pingSamples;
  }

  /** The vactrol's light v, 0..1: the VCA's gain */
  float getLevel() const {
    return v;
  }
  /** Set the light v, 0..1, at once */
  void setLevel(float value){
    v = std::min(std::max(value, 0.0f), 1.0f);
    if(circuit)
      network.setLight(v);
  }
  /** The cutoff (Hz) at the present light */
  float getCutoff() const {
    return fmin + (fmax - fmin) * v * v;
  }

  /** Dark, the filter cleared and any ping ended */
  void reset(){
    v = 0;
    s1 = s2 = 0;
    pingLeft = 0;
    if(circuit)
      resetNetwork();
  }

  /** One sample at the held control */
  float process(float x){
    if(circuit)
      return circuitStep(x, circuitDrive(control));
    float y;
    run(&x, &y, &control, 0, 1);
    return y;
  }

  void process(FloatArray input, FloatArray output){
    process(input.getData(), output.getData(), std::min(input.getSize(), output.getSize()));
  }

  /** A block at the held control */
  void process(const float* input, float* output, size_t len){
    if(circuit){
      for(size_t i = 0; i < len; ++i)
        output[i] = circuitStep(input[i], circuitDrive(control));
      return;
    }
    run(input, output, &control, 0, len);
  }

  /** A block with a control (0..1) per sample; the last becomes the held one */
  void process(const float* input, float* output, const float* ctrl, size_t len){
    if(len == 0)
      return;
    if(circuit){
      for(size_t i = 0; i < len; ++i)
        output[i] = circuitStep(input[i], circuitDrive(std::min(std::max(ctrl[i], 0.0f), 1.0f)));
    }else{
      run(input, output, ctrl, 1, len);
    }
    control = std::min(std::max(ctrl[len - 1], 0.0f), 1.0f);
  }

  /** tan(x) by the [5/4] Lambert continued fraction, 0 <= x < pi / 2 */
  static float tanApprox(float x){
    float p, r;
    tanFraction(x, p, r);
    return p / r;
  }

  static LowPassGate* create(float sr){
    return new LowPassGate(sr);
  }
  static void destroy(LowPassGate* obj){
    delete obj;
  }

private:
  float sr;
  Mode mode = BOTH;
  float attackMs = 12, decayMs = 250, depth = 3;
  // the vactrol's x at v = 0: 1 / (tau fs)
  float attackX, decayX;
  float fmin, fmax, w0, wspan;
  float q;
  // the filter's damping, 1 / (2 Q), in the present mode
  float R;
  float control = 0;
  float pingMs = 8, pingLevel = 0;
  int pingSamples = 0, pingLeft = 0;
  float v, s1, s2;
  bool circuit = false;
  float currentKnee, currentLevel, lowSlope, highSlope;
  LowPassGateCircuit<float> network;

  void resetNetwork(){
    network.setColumn(mode == VCA ? LowPassGateCircuit<float>::VCA_COLUMN
                      : mode == LOWPASS ? LowPassGateCircuit<float>::LOWPASS_COLUMN
                      : LowPassGateCircuit<float>::BOTH_COLUMN);
    network.setLight(v);
    network.reset();
  }

  /** The LED current into the vactrol: the control's, plus the ping's while it lasts */
  float circuitDrive(float c){
    float i = getCurrent(c);
    if(pingLeft > 0){
      --pingLeft;
      i = std::min(i + pingLevel, 1.0f);
    }
    return i;
  }

  float circuitStep(float x, float c){
    float rate = (c > v ? attackX : decayX) * (1.0f + depth * v);
    rate = std::min(rate, 1.0f);
    v += rate * (1.0f - 0.5f * rate * (1.0f - rate * (1.0f / 3.0f))) * (c - v);
    v = v < DARK ? 0.0f : v;
    return network.process(x, v);
  }

  void updateTimes(){
    attackX = attackMs > 0 ? 1000.0f / (attackMs * sr) : 1.0f;
    decayX = decayMs > 0 ? 1000.0f / (decayMs * sr) : 1.0f;
    setPingTime(pingMs);
  }

  void updateDamping(){
    R = 0.5f / (mode == BOTH ? BOTH_Q : q);
  }

  static void tanFraction(float x, float& p, float& r){
    float x2 = x * x;
    p = x * (945.0f + x2 * (-105.0f + x2));
    r = 945.0f + x2 * (-420.0f + 15.0f * x2);
  }

  // The vactrol's light lv one sample on toward the control c
  __attribute__((always_inline)) static inline void light(float c, float& lv, float ax, float dx, float dp){
    float rate = (c > lv ? ax : dx) * (1.0f + dp * lv);
    rate = std::min(rate, 1.0f);
    lv += rate * (1.0f - 0.5f * rate * (1.0f - rate * (1.0f / 3.0f))) * (c - lv);
    lv = lv < DARK ? 0.0f : lv;
  }

  // The block loop, one call a block: the light, the filter and the ping in
  // locals, since through the members the output's stores (which may alias
  // them) would have them reloaded and stored every sample. The control is
  // ctrl's every inc-th value (inc 0: the held one), clamped to 0..1, the
  // larger of it and the ping's level while that lasts; stepped by inc, not
  // indexed by inc i, which GCC -O3 would compile twice over. BOTH's VCA is
  // a multiply by lv x 1 + 0 (LOWPASS: lv x 0 + 1), not a branch, so the
  // two modes share one loop.
  __attribute__((noinline, noclone)) void run(const float* input, float* output, const float* ctrl, size_t inc,
                                              size_t len){
    float lv = v, f1 = s1, f2 = s2;
    int left = pingLeft;
    const float ax = attackX, dx = decayX, dp = depth, lo = w0, span = wspan, damp = R;
    const float level = pingLevel;
    if(mode == VCA){
      for(size_t i = 0; i < len; ++i, ctrl += inc){
        float c = std::min(std::max(*ctrl, 0.0f), 1.0f);
        if(left > 0){
          --left;
          c = std::max(c, level);
        }
        light(c, lv, ax, dx, dp);
        output[i] = input[i] * lv;
      }
    }else{
      const float vca = mode == BOTH ? 1.0f : 0.0f, flat = 1.0f - vca;
      for(size_t i = 0; i < len; ++i, ctrl += inc){
        float c = std::min(std::max(*ctrl, 0.0f), 1.0f);
        if(left > 0){
          --left;
          c = std::max(c, level);
        }
        light(c, lv, ax, dx, dp);
        // g = p / r, h = 1 / (1 + 2 R g + g^2): with E = r^2 + 2 R p r + p^2
        // and D = 1 / (r E), g = p E D and h = r^3 D
        float p, r;
        tanFraction(lo + span * lv * lv, p, r);
        float E = r * r + 2.0f * damp * p * r + p * p;
        float D = 1.0f / (r * E);
        float g = p * E * D;
        float h = r * r * r * D;
        float hp = (input[i] - (2.0f * damp + g) * f1 - f2) * h;
        float bp = g * hp + f1;
        f1 = g * hp + bp;
        float lp = g * bp + f2;
        f2 = g * bp + lp;
        output[i] = lp * (lv * vca + flat);
      }
    }
    v = lv;
    s1 = f1;
    s2 = f2;
    pingLeft = left;
  }
};

#endif // __LowPassGate_h__
