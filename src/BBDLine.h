#ifndef __BBDLine_h__
#define __BBDLine_h__

#include "owlmath.h"
#include "SignalProcessor.h"

/**
 * A bucket-brigade delay line (BBD), after Holters and Parker's combined
 * model of the device and its input and output filters (DAFx-18).
 *
 * A BBD of N stages driven by a clock f_clk takes one sample of its input
 * per clock period and holds each output sample for one period: a FIFO of
 * N/2 values at the clock rate, with a delay of N / (2 f_clk). Moving the
 * clock bends the pitch as an analog BBD does, with no crossfade. The
 * audio-rate input reaches the FIFO through the anti-alias filter H_in,
 * and the held FIFO output reaches the audio rate through the
 * reconstruction filter H_out; those analog filters are the resampling
 * kernels. Each is a sum of one-pole sections r/(s - p): H_in's output at
 * a clock instant (k + d) Ts is sum Ts r pbar^d x[k], with pbar = e^(p Ts)
 * and x the section's audio-rate state; each step D of the held output at
 * (k - 1 + d) Ts adds (r/p) pbar^(1-d) D to H_out's state, and the output
 * is H0 times the held value plus the sum of those states, H0 = -sum r/p.
 * Conjugate pole pairs are taken as one complex section and twice its real
 * part.
 *
 * The paper evaluates pbar^d by a table or polynomial for every clock
 * event. Here the events of each kind are one clock period P (in samples)
 * apart, so d advances by frac(P) or frac(P) - 1, and pbar^d is updated by
 * one complex multiply per event from two factors set with the clock; it
 * is recomputed exactly whenever the clock changes and every RESYNC_EVENTS
 * events, so float rounding does not accumulate. Every clock trajectory is
 * stable: all sections decay.
 *
 * The tracking filters (the default): both filters are the same
 * Butterworth low-pass of the given order (1 to MAX_ORDER), unity at DC.
 * Its cutoff tracks the clock, ratio * f_clk
 * (default f_clk / 3, as in BBD pedals with tracking filters, which keep
 * short delays bright and long ones dark), up to maxCutoff; ratio 0 fixes
 * the cutoff at maxCutoff. The model's own aliasing (the audio samples are
 * an impulse train to H_in, and H_out's images fold at the audio rate)
 * stays small only while the filters attenuate well at the audio Nyquist,
 * hence the default maxCutoff of fs/4; orders 1 and 2 pass too much of it
 * (a DC gain off by up to 4% and 0.4% at 20 ms, against 2e-4 from order 3).
 *
 * The fixed filters (setFixedFilters()): the anti-alias and reconstruction
 * filters of a two-MN3005 delay inspired by the Deluxe Memory Man (from the
 * component values in madbeanpedals' Tourbus build document), their
 * audio-band poles as all-pole low-passes, unity at DC:
 * H_in third order (4.87 kHz, and Q 1.01 at 3.65 kHz), H_out fifth
 * (7.57 kHz, Q 0.61 at 3.71 kHz and Q 1.58 at 3.69 kHz). The pair peaks
 * +0.8 dB at 2 kHz re 1 kHz, is -3 dB at 3.63 kHz and -63 dB at 10 kHz,
 * at every clock: the circuit's brightness does not follow the delay, and
 * its steep H_out keeps the clock's images (f_clk - f) low at long delays.
 * The circuit's coupling capacitors (high-passes below 10 Hz) and its
 * passband gains (H_in +2.6 dB, H_out -2.9 dB) are left out. The order and
 * the tracking settings are kept for when the tracking filters return.
 * setFixedFilterScale(k) scales both filters' poles by k, the response's
 * frequencies with them (k 1: the circuit's): a tone control that keeps
 * the pair's shape, its 3.63 kHz -3 dB at 3.63 k kHz.
 *
 * What the paper leaves out, as options (all off by default):
 * - a 2:1 compander in the NE570 arrangement, so that noise added in the
 *   BBD falls with the signal, and the gain breathes. The compressor's
 *   detector senses its own output, v = u REF / e(v), and the expander's
 *   the line's output, y' = y e(y) / REF (e: a one-pole rectified average,
 *   the compander time constant; REF COMPANDER_REF, or the circuit's
 *   C11_COMPANDER_REF through setCompanderReference(), which sets where
 *   the compressed signal sits against the line's noise: avg|v|^2 = REF
 *   avg|u|). Both detectors then follow the same
 *   compressed signal, one transit apart, and both gains are taken from
 *   the previous sample's envelope, so the expander's gain is the inverse
 *   of the compressor's at write time, onsets included, and the round trip
 *   is linear: a burst's echo has the steady-state gain, and in a feedback
 *   loop a burst decays as the loop gain says. Detecting the input instead
 *   gains at every onset (the compressor's envelope still low, the
 *   expander's lagging), which in a loop sustains a pulse train. The
 *   line's loss counts twice: a loss g in the line comes out as g^2. The
 *   compressor's gain is at most 1 / COMPANDER_FLOOR; below that, in
 *   silence, the expander pushes the line's noise down;
 * - bucket noise, white, of the given RMS, added to every output sample of
 *   the FIFO, then shaped by H_out;
 * - charge leakage, a loss of e^(-delay / tau) through the line, darker in
 *   level at long delays;
 * - the c11 circuit's coupling capacitors (setCouplings()), as one-pole
 *   high-passes (bilinear) where the circuit has them: the line's own,
 *   1.47 Hz into H_in and 8.18 Hz out of H_out (the reconstruction
 *   filter's two low shelves under 1.4 Hz are left out); with the
 *   compander, the compressor's input (C6 into R3 || R9, 47 Hz) and the
 *   expander's (C15 into R1 || R2, 24 Hz), both ahead of their gain cells
 *   and detectors, and the compressor's output coupling to its cell and
 *   detector (C10 into R1 || R2, 5.1 Hz) with the DC loop that holds its
 *   output at DC (R10, R11 68k, C7 10u). The compressor then solves its
 *   feedback loop per sample: out (a + G rho aT) = G u' - s - G rho sT,
 *   G = REF / e at the previous sample's envelope (as without them), a, s
 *   C10's high-pass coefficient and state, aT, sT the DC loop's low-pass
 *   (0.47 Hz) and rho = (R3 || R9) / (R10 + R11) its current against the
 *   input's. The onsets differ from the uncoupled round trip: an onset
 *   from silence leaves the compressed signal an offset that the couplings
 *   take out, and the detectors read the coupled signals, as the
 *   circuit's do.
 * Nonlinearity and clock feedthrough are not modelled (FeedbackGovernor, TapeStage).
 *
 * Use: setDelay() or setClock() once per block (smoothed by the caller for
 * tape-like ballistics, or stepped), then process(). A step of the clock is
 * a pitch step for one transit, not a click.
 *
 * Cost: the clock events, two per period, dominate: 2 f_clk / fs events a
 * sample, each 6 mul per complex section and 2 per real one (14 at order
 * 5), plus 19 mul a sample of audio-rate updates. With 4096 stages (a
 * Memory Man-like line) that is 0.28 events a sample at 300 ms and 4.3 at
 * 20 ms. A clock change costs 7 complex exponentials per complex section
 * and 7 expf for the real one. On the host (tools/bench/BBDLineBench.cpp,
 * order 5) 8 ns a sample at 300 ms and 32 ns at 20 ms, 17 and 41 ns with
 * a clock change every block; order 3, 6 and 25 ns. The fixed filters
 * have order 3 in and 5 out: between the two; a change of their scale
 * costs what a clock change does (both in one block, twice). The couplings
 * add four one-pole high-passes and, with the compander, a division a
 * sample: about 9 ns a sample more on a loaded host.
 * Memory: the FIFO, maxStages / 2 floats, allocated in create() (any
 * segment: it is touched twice per clock period); nothing is allocated
 * while processing.
 */
class BBDLine : public SignalProcessor {
public:
  static constexpr int MAX_ORDER = 7;
  static constexpr int DEFAULT_ORDER = 5;
  static constexpr size_t DEFAULT_STAGES = 4096;
  static constexpr float MIN_CLOCK = 1000.0f;
  static constexpr float MAX_CLOCK = 200000.0f;
  static constexpr float DEFAULT_CUTOFF_RATIO = 1.0f / 3.0f;
  /** of the sample rate */
  static constexpr float DEFAULT_MAX_CUTOFF = 0.25f;
  /** cutoffs above this fraction of the sample rate are clamped */
  static constexpr float CUTOFF_LIMIT = 0.45f;
  static constexpr float COMPANDER_REF = 0.5f;
  /**
   * the c11 NE570 compressor's unity-gain level, its rectified average
   * (1.0 V RMS, 1 V = full scale)
   */
  static constexpr float C11_COMPANDER_REF = 0.904f;
  /** the range of setCompanderReference() */
  static constexpr float MIN_COMPANDER_REF = 1e-3f;
  static constexpr float MAX_COMPANDER_REF = 1e3f;
  /** the most bucket noise, RMS: full scale */
  static constexpr float MAX_NOISE = 1.0f;
  /** the range of setFixedFilterScale() */
  static constexpr float MIN_FIXED_SCALE = 0.25f;
  static constexpr float MAX_FIXED_SCALE = 2.0f;
  /** the compressor's largest gain is 1 / COMPANDER_FLOOR, 40 dB */
  static constexpr float COMPANDER_FLOOR = 0.01f;
  static constexpr float DEFAULT_COMPANDER_TIME = 0.01f;
  static constexpr int RESYNC_EVENTS = 1024;

private:
  static constexpr int MAX_PAIRS = MAX_ORDER / 2;
  struct Cplx {
    float re;
    float im;
  };
  static Cplx cmul(Cplx a, Cplx b){
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
  }
  static Cplx cdiv(Cplx a, Cplx b){
    float n = b.re * b.re + b.im * b.im;
    return {(a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n};
  }
  static Cplx cexp(Cplx a, float t){
    float m = expf(a.re * t);
    return {m * cosf(a.im * t), m * sinf(a.im * t)};
  }

  // a filter as one-pole sections, its poles in units of a frequency
  // (1 rad/s at the cutoff for the Butterworth prototype): pairs (upper
  // half-plane poles) and the real pole, their residues, 2 r/p for a pair
  // and r/p for the real pole, and H0 = -sum r/p
  struct Kernel {
    int pairs = 0;
    bool hasReal = false;
    Cplx pn[MAX_PAIRS];
    Cplx rn[MAX_PAIRS];
    float pnReal = -1.0f;
    float rnReal = 0.0f;
    float cRe[MAX_PAIRS], cIm[MAX_PAIRS], cR = 0;
    float h0 = 1.0f;
  };
  // the c11 kernels: each a real pole and pairs, in units of C11_UNIT Hz
  static constexpr int C11_IN_PAIRS = 1;
  static constexpr int C11_OUT_PAIRS = 2;
  static constexpr float C11_UNIT = 1000.0f;
  // a one-pole high-pass, s tau / (1 + s tau), by the bilinear transform
  struct HighPass {
    float a = 1, b = 0, x = 0, y = 0;
    void set(float tau, float sr){
      float k = 2 * tau * sr;
      a = k / (1 + k);
      b = (k - 1) / (k + 1);
    }
    float process(float in){
      y = a * (in - x) + b * y;
      x = in;
      return y;
    }
    void clear(){
      x = y = 0;
    }
  };
  // the circuit's couplings: time constants in seconds, from the components;
  // the line's from the anti-alias and reconstruction filters' poles under
  // 100 Hz
  static constexpr float C11_LINE_IN_TAU = 1 / (2 * (float)M_PI * 1.46776f);
  static constexpr float C11_LINE_OUT_TAU = 1 / (2 * (float)M_PI * 8.18089f);
  // C6 220n, R3 20k || R9 68k
  static constexpr float C11_COMP_IN_TAU = 220e-9f * 15454.5f;
  // C10 4u7, C15 1u, each into R1 10k || R2 20k
  static constexpr float C11_COMP_OUT_TAU = 4.7e-6f * 6666.67f;
  static constexpr float C11_EXP_IN_TAU = 1e-6f * 6666.67f;
  // C7 10u, R10 || R11; the loop's current against the input's
  static constexpr float C11_DC_TAU = 10e-6f * 34000.0f;
  static constexpr float C11_DC_RATIO = 15454.5f / 136000.0f;


  float sr;
  float* fifo;
  size_t maxSize;
  size_t size;
  size_t w = 0;
  Kernel butterworth;
  Kernel c11In;
  Kernel c11Out;
  bool fixedFilters = false;
  float fixedScale = 1.0f;
  // the current kernels' sizes, and H_out's H0 and 2 r/p (r/p real)
  int pairsIn = 0;
  bool hasRealIn = false;
  int pairsOut = 0;
  bool hasRealOut = false;
  float h0 = 1.0f;
  float coutRe[MAX_PAIRS], coutIm[MAX_PAIRS], coutR = 0;
  // with the clock, for each filter: p Ts; pbar; [wrap] the input events'
  // step of pbar^d, pbar^F and pbar^(F-1), and the output events' step of
  // pbar^(1-d), pbar^-F and pbar^(1-F); 2 Ts r
  float ptsInRe[MAX_PAIRS], ptsInIm[MAX_PAIRS], ptsInR = 0;
  float ptsOutRe[MAX_PAIRS], ptsOutIm[MAX_PAIRS], ptsOutR = 0;
  float zpInRe[MAX_PAIRS], zpInIm[MAX_PAIRS], zpInR = 0;
  float zpOutRe[MAX_PAIRS], zpOutIm[MAX_PAIRS], zpOutR = 0;
  float zinRe[2][MAX_PAIRS], zinIm[2][MAX_PAIRS], zinR[2] = {1, 1};
  float zoutRe[2][MAX_PAIRS], zoutIm[2][MAX_PAIRS], zoutR[2] = {1, 1};
  float cinRe[MAX_PAIRS], cinIm[MAX_PAIRS], cinR = 0;
  // state: the sections, and the gains of the next input event, Ts r pbar^d,
  // and output event, (r/p) pbar^(1-d) (twice that for a pair)
  float xinRe[MAX_PAIRS], xinIm[MAX_PAIRS], xinR = 0;
  float xoutRe[MAX_PAIRS], xoutIm[MAX_PAIRS], xoutR = 0;
  float ginRe[MAX_PAIRS], ginIm[MAX_PAIRS], ginR = 0;
  float goutRe[MAX_PAIRS], goutIm[MAX_PAIRS], goutR = 0;
  float held = 0;
  float clock = 0;
  float period = 0;
  float half = 0;
  float frac = 0;
  float next = 0;
  int parity = 0;
  int events = 0;
  float ratio = DEFAULT_CUTOFF_RATIO;
  float maxCutoff;
  float cutoff = 0;
  // options
  bool compander = false;
  float compCoeff = 0;
  float compRef = COMPANDER_REF;
  float compInv = 1.0f / COMPANDER_REF;
  // the compressor's envelope, of its output, and the expander's, of the
  // line's output
  float envComp = COMPANDER_REF * COMPANDER_FLOOR;
  float envExp = 0;
  float noiseAmp = 0;
  uint32_t seed = 0x9e3779b9u;
  float leakTau = 0;
  float leak = 1;
  bool couplings = false;
  HighPass lineIn, lineOut, compIn, expIn;
  // C10's high-pass (a, b) and the DC loop's low-pass (a, b); their state:
  // the compressor's last output, its last output behind C10, the loop's
  float fbA = 1, fbB = 0, dcA = 0, dcB = 0;
  float fbOut = 0, fbV = 0, dcLp = 0;

  // the sections of gain / prod(s - p_j) over the poles all[0..order):
  // all[k], k < pairs, the upper half of the pairs, all[pairs] the real
  // pole (odd orders), the conjugates after them
  static void makeKernel(Kernel& kn, const Cplx* all, int order, float gain){
    kn.pairs = order / 2;
    kn.hasReal = order & 1;
    // residues: gain / prod_{j != k} (p_k - p_j)
    kn.h0 = 0;
    for(int k = 0; k < kn.pairs + (kn.hasReal ? 1 : 0); ++k){
      Cplx prod = {1.0f, 0.0f};
      for(int j = 0; j < order; ++j)
        if(j != k)
          prod = cmul(prod, {all[k].re - all[j].re, all[k].im - all[j].im});
      Cplx r = cdiv({gain, 0.0f}, prod);
      Cplx rp = cdiv(r, all[k]);
      if(k < kn.pairs){
        kn.pn[k] = all[k];
        kn.rn[k] = r;
        kn.cRe[k] = 2 * rp.re;
        kn.cIm[k] = 2 * rp.im;
        kn.h0 -= 2 * rp.re;
      }else{
        kn.pnReal = all[k].re;
        kn.rnReal = r.re;
        kn.cR = rp.re;
        kn.h0 -= rp.re;
      }
    }
  }

  void design(int order){
    // Butterworth poles e^(i pi (2k + K + 1) / 2K), k = 0..K-1; the upper
    // half of the pairs is k < pairs, the real pole -1 sits at k = pairs
    Cplx all[MAX_ORDER];
    for(int k = 0; k < order; ++k){
      float th = (float)M_PI * (2 * k + order + 1) / (2.0f * order);
      all[k] = {cosf(th), sinf(th)};
    }
    if(order & 1)
      all[order / 2] = {-1.0f, 0.0f};
    makeKernel(butterworth, all, order, 1.0f);
  }

  // an all-pole low-pass, unity at DC, from its pairs' upper poles and its
  // real pole
  static void makeAllPole(Kernel& kn, const Cplx* upper, int pairs, float real){
    Cplx all[MAX_ORDER];
    int order = 2 * pairs + 1;
    for(int k = 0; k < pairs; ++k){
      all[k] = upper[k];
      all[pairs + 1 + k] = {upper[k].re, -upper[k].im};
    }
    all[pairs] = {real, 0.0f};
    // the DC gain of 1 / prod(s - p_j) is 1 / prod(-p_j)
    Cplx g = {1.0f, 0.0f};
    for(int j = 0; j < order; ++j)
      g = cmul(g, {-all[j].re, -all[j].im});
    makeKernel(kn, all, order, g.re);
  }

  void designC11(){
    // the anti-alias and reconstruction filters at the trimmers' mid
    // settings: their poles above 100 Hz
    const Cplx in[C11_IN_PAIRS] = {{-1.80590089f, 3.16940268f}};
    const Cplx out[C11_OUT_PAIRS] = {{-3.02915443f, 2.14622430f}, {-1.16740344f, 3.49529526f}};
    makeAllPole(c11In, in, C11_IN_PAIRS, -4.86778257f);
    makeAllPole(c11Out, out, C11_OUT_PAIRS, -7.56920026f);
  }

  // H_in's p Ts and pbar at wc rad per sample, and the input events' steps
  void inCoefficients(const Kernel& kn, float wc){
    for(int m = 0; m < kn.pairs; ++m){
      Cplx pts = {wc * kn.pn[m].re, wc * kn.pn[m].im};
      ptsInRe[m] = pts.re;
      ptsInIm[m] = pts.im;
      Cplx z[3] = {cexp(pts, 1.0f), cexp(pts, frac), cexp(pts, frac - 1.0f)};
      zpInRe[m] = z[0].re;
      zpInIm[m] = z[0].im;
      for(int k = 0; k < 2; ++k){
        zinRe[k][m] = z[1 + k].re;
        zinIm[k][m] = z[1 + k].im;
      }
      // 2 Ts r = 2 Ts (wc sr) rn
      cinRe[m] = 2 * wc * kn.rn[m].re;
      cinIm[m] = 2 * wc * kn.rn[m].im;
    }
    if(kn.hasReal){
      ptsInR = wc * kn.pnReal;
      zpInR = expf(ptsInR);
      zinR[0] = expf(ptsInR * frac);
      zinR[1] = expf(ptsInR * (frac - 1.0f));
      cinR = wc * kn.rnReal;
    }
  }

  // the same for H_out and the output events; shared: H_out is H_in's
  // kernel, whose p Ts and pbar are already set
  void outCoefficients(const Kernel& kn, float wc, bool shared){
    for(int m = 0; m < kn.pairs; ++m){
      Cplx pts = {wc * kn.pn[m].re, wc * kn.pn[m].im};
      ptsOutRe[m] = pts.re;
      ptsOutIm[m] = pts.im;
      Cplx zp = shared ? Cplx{zpInRe[m], zpInIm[m]} : cexp(pts, 1.0f);
      zpOutRe[m] = zp.re;
      zpOutIm[m] = zp.im;
      Cplx z[2] = {cexp(pts, -frac), cexp(pts, 1.0f - frac)};
      for(int k = 0; k < 2; ++k){
        zoutRe[k][m] = z[k].re;
        zoutIm[k][m] = z[k].im;
      }
      coutRe[m] = kn.cRe[m];
      coutIm[m] = kn.cIm[m];
    }
    if(kn.hasReal){
      ptsOutR = wc * kn.pnReal;
      zpOutR = shared ? zpInR : expf(ptsOutR);
      zoutR[0] = expf(-ptsOutR * frac);
      zoutR[1] = expf(ptsOutR * (1.0f - frac));
      coutR = kn.cR;
    }
  }

  void updateCoefficients(){
    period = sr / clock;
    half = 0.5f * period;
    frac = period - floorf(period);
    const Kernel& kin = fixedFilters ? c11In : butterworth;
    const Kernel& kout = fixedFilters ? c11Out : butterworth;
    // rad per sample
    float wc = 2.0f * (float)M_PI * (fixedFilters ? C11_UNIT * fixedScale : cutoff) / sr;
    pairsIn = kin.pairs;
    hasRealIn = kin.hasReal;
    pairsOut = kout.pairs;
    hasRealOut = kout.hasReal;
    h0 = kout.h0;
    inCoefficients(kin, wc);
    outCoefficients(kout, wc, &kin == &kout);
    leak = leakTau > 0 ? expf(-getDelay() / leakTau) : 1.0f;
    resync();
  }

  // the gains of the pending input and output events, from their times
  void resync(){
    float tIn = parity == 0 ? next : next + half;
    float tOut = parity == 1 ? next : next + half;
    float dIn = tIn - floorf(tIn);
    float dOut = tOut - floorf(tOut);
    for(int m = 0; m < pairsIn; ++m){
      Cplx g = cmul({cinRe[m], cinIm[m]}, cexp({ptsInRe[m], ptsInIm[m]}, dIn));
      ginRe[m] = g.re;
      ginIm[m] = g.im;
    }
    for(int m = 0; m < pairsOut; ++m){
      Cplx g = cmul({coutRe[m], coutIm[m]}, cexp({ptsOutRe[m], ptsOutIm[m]}, 1.0f - dOut));
      goutRe[m] = g.re;
      goutIm[m] = g.im;
    }
    if(hasRealIn)
      ginR = cinR * expf(ptsInR * dIn);
    if(hasRealOut)
      goutR = coutR * expf(ptsOutR * (1.0f - dOut));
    events = 0;
  }

  void clearSections(){
    for(int m = 0; m < MAX_PAIRS; ++m)
      xinRe[m] = xinIm[m] = xoutRe[m] = xoutIm[m] = 0;
    xinR = xoutR = 0;
  }

  void resetCompander(){
    envComp = compRef * COMPANDER_FLOOR;
    envExp = 0;
    compIn.clear();
    expIn.clear();
    fbOut = fbV = dcLp = 0;
  }

  void setCouplingCoefficients(){
    lineIn.set(C11_LINE_IN_TAU, sr);
    lineOut.set(C11_LINE_OUT_TAU, sr);
    compIn.set(C11_COMP_IN_TAU, sr);
    expIn.set(C11_EXP_IN_TAU, sr);
    HighPass fb;
    fb.set(C11_COMP_OUT_TAU, sr);
    fbA = fb.a;
    fbB = fb.b;
    // R10 + R11 and C7 as a low-pass of tau C11_DC_TAU: aT (1 + z^-1), bT
    float k = 2 * C11_DC_TAU * sr;
    dcA = 1 / (1 + k);
    dcB = (k - 1) / (k + 1);
  }

  // the compressor with the c11 couplings: C6 into the cell, whose
  // feedback reads the output through C10, plus the DC loop's current
  float compressCoupled(float u, float g){
    float x = compIn.process(u) * g;
    float s = fbB * fbV - fbA * fbOut;
    float sT = dcA * fbOut + dcB * dcLp;
    float gr = g * C11_DC_RATIO;
    float out = (x - s - gr * sT) / (fbA + gr * dcA);
    fbV = fbA * out + s;
    dcLp = dcA * out + sT;
    fbOut = out;
    envComp = compCoeff * envComp + (1 - compCoeff) * fabsf(fbV);
    return out;
  }

  float noise(){
    seed = seed * 1664525u + 1013904223u;
    // uniform in [-1, 1), RMS 1 / sqrt(3)
    return noiseAmp * ((int32_t)seed * (1.0f / 2147483648.0f));
  }

public:
  BBDLine(float* buffer, size_t maxStages, float sampleRate, int order)
    : sr(sampleRate), fifo(buffer), maxSize(maxStages / 2), size(maxStages / 2),
      maxCutoff(DEFAULT_MAX_CUTOFF * sampleRate) {
    design(order < 1 ? 1 : order > MAX_ORDER ? MAX_ORDER : order);
    designC11();
    setCouplingCoefficients();
    setCompanderTime(DEFAULT_COMPANDER_TIME);
    clock = 0; // outside MIN_CLOCK..MAX_CLOCK: setDelay() always sets the clock and its coefficients
    setDelay(0.1f);
    reset();
  }

  /**
   * maxStages: the longest line (even, 2 or more); order: the filters'
   * order, 1 to MAX_ORDER. The line starts with maxStages and a 100 ms
   * delay (the clock clamped to MIN_CLOCK..MAX_CLOCK).
   */
  static BBDLine* create(float sampleRate, size_t maxStages = DEFAULT_STAGES,
                         int order = DEFAULT_ORDER){
    if(maxStages < 2)
      maxStages = 2;
    float* buffer = new float[maxStages / 2];
    return new BBDLine(buffer, maxStages, sampleRate, order);
  }

  static void destroy(BBDLine* line){
    if(line){
      delete[] line->fifo;
      delete line;
    }
  }

  void reset(){
    for(size_t i = 0; i < maxSize; ++i)
      fifo[i] = 0;
    w = 0;
    clearSections();
    held = 0;
    next = 0;
    parity = 0;
    lineIn.clear();
    lineOut.clear();
    resetCompander();
    resync();
  }

  /**
   * The number of stages, even, 2 to maxStages. Changing it moves the read
   * point: do it while silent or behind a crossfade.
   */
  void setStages(size_t stages){
    size_t s = stages / 2;
    s = s < 1 ? 1 : s > maxSize ? maxSize : s;
    if(s != size){
      size = s;
      if(w >= size)
        w = 0;
      updateCoefficients();
    }
  }

  size_t getStages() const {
    return 2 * size;
  }

  /** The clock in Hz, clamped to MIN_CLOCK..MAX_CLOCK. */
  void setClock(float hz){
    // on the bits for the upper end: a NaN clock would never end process()'s clock loop, and under -ffast-math a
    // float compare can let NaN through
    hz = fabs_below(hz, MAX_CLOCK) ? std::max(hz, MIN_CLOCK) : hz > 0 ? MAX_CLOCK : MIN_CLOCK;
    if(hz == clock)
      return;
    clock = hz;
    float fc = ratio > 0 ? ratio * clock : maxCutoff;
    fc = fc > maxCutoff ? maxCutoff : fc;
    cutoff = std::clamp(fc, 0.0f, CUTOFF_LIMIT * sr); // a negative cutoff would be an unstable pole
    updateCoefficients();
  }

  float getClock() const {
    return clock;
  }

  /** The delay in seconds, N / (2 f_clk), through the clock. */
  void setDelay(float seconds){
    setClock(size / (seconds > 0 ? seconds : 1e-6f));
  }

  /** N / (2 f_clk), in seconds: the FIFO's delay, without the filters' */
  float getDelay() const {
    return size / clock;
  }

  /** The tracking filters' current cutoff (-3 dB each), Hz. */
  float getCutoff() const {
    return cutoff;
  }

  /**
   * The c11 circuit's fixed filters (on) or the tracking Butterworths
   * (off, the default). Switching clears the filters' state: do it while
   * silent, or reset() after it.
   */
  void setFixedFilters(bool on){
    if(on == fixedFilters)
      return;
    fixedFilters = on;
    clearSections();
    updateCoefficients();
  }

  bool getFixedFilters() const {
    return fixedFilters;
  }

  /**
   * The fixed filters' frequency scale k, MIN_FIXED_SCALE to
   * MAX_FIXED_SCALE (1, the circuit's, by default): every pole of both
   * filters times k. Above 1 they stop less of the clock's images at
   * long delays. Kept while the tracking filters are on. A change takes
   * effect at once, as a clock change does, without clearing the
   * filters' state: once a block is smooth enough for a slow sweep.
   */
  void setFixedFilterScale(float k){
    k = k < MIN_FIXED_SCALE ? MIN_FIXED_SCALE : k > MAX_FIXED_SCALE ? MAX_FIXED_SCALE : k;
    if(k == fixedScale)
      return;
    fixedScale = k;
    if(fixedFilters)
      updateCoefficients();
  }

  float getFixedFilterScale() const {
    return fixedScale;
  }

  /**
   * The tracking filters' cutoff, ratio * f_clk up to maxCutoff Hz; ratio
   * 0: fixed at maxCutoff. Takes effect at once.
   */
  void setTracking(float cutoffRatio, float maxCutoffHz){
    ratio = cutoffRatio > 0 ? cutoffRatio : 0;
    maxCutoff = maxCutoffHz;
    float hz = clock;
    clock = 0;
    setClock(hz);
  }

  void setCompander(bool on){
    if(on && !compander)
      resetCompander();
    compander = on;
  }

  /** The compander's detector time constant, seconds. */
  void setCompanderTime(float seconds){
    // under 1/80 of a sample, e^-80: 0 in effect, and within fast_expf()'s range (owlmath.h); a negative time would grow
    compCoeff = expf(-1.0f / std::max(seconds * sr, 0.0125f));
  }

  /**
   * The compander's reference level REF, the rectified average at which
   * the compressor has unity gain: COMPANDER_REF by default,
   * C11_COMPANDER_REF for the c11 circuit's. A higher REF puts the
   * compressed signal higher against the bucket noise (the line's
   * signal-to-noise ratio up by 10 log10 of the ratio of REFs) and the
   * compressor's floor at REF COMPANDER_FLOOR. The round trip's gain does
   * not change. Held within MIN_COMPANDER_REF to MAX_COMPANDER_REF; 0 or
   * less is COMPANDER_REF. Takes effect at once.
   */
  void setCompanderReference(float ref){
    float r = ref > 0 ? std::clamp(ref, MIN_COMPANDER_REF, MAX_COMPANDER_REF) : COMPANDER_REF;
    if(r == compRef)
      return;
    // carry the envelopes over to the new level: avg|v| scales as sqrt(REF)
    float k = sqrtf(r / compRef);
    envComp *= k;
    envExp *= k;
    compRef = r;
    compInv = 1.0f / r;
  }

  float getCompanderReference() const {
    return compRef;
  }

  /**
   * The compressor's envelope: the rectified average of the compressed
   * signal entering the line (behind C10 with the couplings), sqrt(REF
   * avg|u|) on a steady input above the floor.
   */
  float getCompressedLevel() const {
    return envComp;
  }

  /** Bucket noise, RMS (0 off), at most MAX_NOISE. */
  void setNoise(float rms){
    noiseAmp = std::min(rms, MAX_NOISE) * 1.7320508f;
  }

  /**
   * The c11 circuit's coupling capacitors (on) or none (off, the
   * default): the line's two high-passes, and with the compander its
   * couplings and DC loop. Switching clears their state.
   */
  void setCouplings(bool on){
    if(on == couplings)
      return;
    couplings = on;
    lineIn.clear();
    lineOut.clear();
    compIn.clear();
    expIn.clear();
    fbOut = fbV = dcLp = 0;
  }

  bool getCouplings() const {
    return couplings;
  }

  /** Charge leakage time constant, seconds (0 off). */
  void setLeak(float tau){
    leakTau = tau > 0 ? tau : 0;
    leak = leakTau > 0 ? expf(-getDelay() / leakTau) : 1.0f;
  }

  using SignalProcessor::process;

  float process(float u){
    if(compander){
      const float lo = compRef * COMPANDER_FLOOR;
      if(couplings){
        u = compressCoupled(u, compRef / (envComp > lo ? envComp : lo));
      }else{
        u *= compRef / (envComp > lo ? envComp : lo);
        envComp = compCoeff * envComp + (1 - compCoeff) * fabsf(u);
      }
    }
    if(couplings)
      u = lineIn.process(u);
    // clock events in [k - 1, k)
    while(next < 1.0f){
      int k = next + frac >= 1.0f;
      if(parity == 0){
        float v = 0;
        for(int m = 0; m < pairsIn; ++m){
          float gr = ginRe[m], gi = ginIm[m], zr = zinRe[k][m], zi = zinIm[k][m];
          v += gr * xinRe[m] - gi * xinIm[m];
          ginRe[m] = gr * zr - gi * zi;
          ginIm[m] = gr * zi + gi * zr;
        }
        if(hasRealIn){
          v += ginR * xinR;
          ginR *= zinR[k];
        }
        fifo[w] = v;
        if(++w >= size)
          w = 0;
      }else{
        float v = fifo[w] * leak;
        if(noiseAmp > 0)
          v += noise();
        float delta = v - held;
        held = v;
        for(int m = 0; m < pairsOut; ++m){
          float gr = goutRe[m], gi = goutIm[m], zr = zoutRe[k][m], zi = zoutIm[k][m];
          xoutRe[m] += gr * delta;
          xoutIm[m] += gi * delta;
          goutRe[m] = gr * zr - gi * zi;
          goutIm[m] = gr * zi + gi * zr;
        }
        if(hasRealOut){
          xoutR += goutR * delta;
          goutR *= zoutR[k];
        }
      }
      parity ^= 1;
      next += half;
      ++events;
    }
    next -= 1.0f;
    float y = h0 * held;
    if(!fixedFilters){
      // one kernel: the same pbar steps both filters' sections
      for(int m = 0; m < pairsIn; ++m){
        float xr = xinRe[m], xi = xinIm[m], zr = zpInRe[m], zi = zpInIm[m];
        xinRe[m] = zr * xr - zi * xi + u;
        xinIm[m] = zr * xi + zi * xr;
        xr = xoutRe[m];
        xi = xoutIm[m];
        y += xr;
        xoutRe[m] = zr * xr - zi * xi;
        xoutIm[m] = zr * xi + zi * xr;
      }
      if(hasRealIn){
        xinR = zpInR * xinR + u;
        y += xoutR;
        xoutR *= zpInR;
      }
    }else{
      for(int m = 0; m < pairsIn; ++m){
        float xr = xinRe[m], xi = xinIm[m], zr = zpInRe[m], zi = zpInIm[m];
        xinRe[m] = zr * xr - zi * xi + u;
        xinIm[m] = zr * xi + zi * xr;
      }
      for(int m = 0; m < pairsOut; ++m){
        float xr = xoutRe[m], xi = xoutIm[m], zr = zpOutRe[m], zi = zpOutIm[m];
        y += xr;
        xoutRe[m] = zr * xr - zi * xi;
        xoutIm[m] = zr * xi + zi * xr;
      }
      if(hasRealIn)
        xinR = zpInR * xinR + u;
      if(hasRealOut){
        y += xoutR;
        xoutR *= zpOutR;
      }
    }
    if(events >= RESYNC_EVENTS)
      resync();
    if(couplings){
      y = lineOut.process(y);
      if(compander)
        y = expIn.process(y);
    }
    if(compander){
      const float e = envExp;
      envExp = compCoeff * envExp + (1 - compCoeff) * fabsf(y);
      y *= e * compInv;
    }
    return y;
  }

  void process(FloatArray input, FloatArray output){
    size_t len = std::min(input.getSize(), output.getSize());
    float* in = input.getData();
    float* out = output.getData();
    for(size_t i = 0; i < len; ++i)
      out[i] = process(in[i]);
  }
};

#endif // __BBDLine_h__
