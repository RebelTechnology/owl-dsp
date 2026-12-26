#include "TestPatch.hpp"
#include "WindBore.h"
#include <complex>
#include <vector>

/*
 * Unit test for WindBore (WindBore.h).
 *
 * Known answers, measured from blown renders:
 * - pitch: every semitone from A1 to A6 (55 to 1760 Hz) within a few cents,
 *   reed, jet and stopped pipe, at a moderate and at full pressure (the
 *   fundamental's frequency from the phase advance of its windowed DFT);
 *   the stopped pipe an octave below the open one of the same length;
 * - spectrum: the reed's even harmonics far below its odd ones and the
 *   stopped pipe's below theirs (the closed-open bores); the jet's even harmonics there
 *   with the jet aimed off the edge and gone with it on the edge (the
 *   symmetric sigmoid);
 * - threshold: the small-signal loop gain is 1 at getThreshold(); a bore
 *   blown just under it falls silent and just over it speaks;
 * - overblowing: a jet a quarter period long sounds the octave.
 * Full pressure at extreme settings stays finite and bounded for ten
 * minutes without its level growing; silence after a note leaves no
 * denormal in the output or the lines; the output does not depend on the
 * block length or on in-place processing; a pressure buffer at a constant
 * value is setPressure() of it; a glide moves the loop's integer delay
 * and lands on the new pitch.
 */
class WindBoreTestPatch : public TestPatch {
public:
  typedef std::complex<double> cd;
  static constexpr float SR = 48000;

  static double noteFrequency(int note){
    return 440.0 * pow(2.0, (note - 69) / 12.0);
  }

  // DFT of y[from, from + w) at f Hz, 4-term Blackman-Harris window,
  // normalised so a sinusoid of amplitude a gives |X| = a / 2
  static cd dft(const float* y, size_t from, size_t w, double f){
    cd sum = 0;
    double norm = 0;
    for(size_t i = 0; i < w; ++i){
      double x = 2 * M_PI * i / (w - 1);
      double win = 0.35875 - 0.48829 * cos(x) + 0.14128 * cos(2 * x) - 0.01168 * cos(3 * x);
      double ph = -2 * M_PI * f * (from + i) / SR;
      sum += win * (double)y[from + i] * cd(cos(ph), sin(ph));
      norm += win;
    }
    return sum / norm;
  }

  // Frequency of the component near f from its phase advance over gap
  // samples, refined twice
  static double phaseFrequency(const float* y, size_t from, size_t w, size_t gap, double f){
    for(int pass = 0; pass < 3; ++pass){
      cd a = dft(y, from, w, f), b = dft(y, from + gap, w, f);
      f += std::arg(b / a) * SR / (2 * M_PI * gap);
    }
    return f;
  }

  static double cents(double f, double ref){
    return 1200 * log2(f / ref);
  }

  // A window of 16 periods of f0, for partials f0 apart
  static size_t windowFor(double f0){
    return max((size_t)(16 * SR / f0), (size_t)1024);
  }

  static double rms(const float* y, size_t n){
    double s = 0;
    for(size_t i = 0; i < n; ++i)
      s += (double)y[i] * y[i];
    return sqrt(s / n);
  }

  struct Blow {
    WindBore::Excitation excitation;
    float pressure, brightness, reflection, noise, jetOffset, jetRatio;
  };

  static WindBore* make(const Blow& b, double f0){
    WindBore* w = WindBore::create(SR, 20);
    w->setExcitation(b.excitation);
    w->setFrequency(f0);
    w->setBrightness(b.brightness);
    w->setReflection(b.reflection);
    w->setNoise(b.noise);
    w->setJetOffset(b.jetOffset);
    w->setJetRatio(b.jetRatio);
    w->setPressure(b.pressure);
    return w;
  }

  static void render(WindBore* w, float* y, size_t n, size_t len = 32){
    for(size_t i = 0; i < n; i += len)
      w->generate(y + i, min(len, n - i));
  }

  // The sounding frequency near f, 1.5 s in, and harmonics 1 to 8 (dB re
  // the first) of it
  static double blown(const Blow& b, double f0, double f, double* harmonics = nullptr){
    WindBore* w = make(b, f0);
    size_t win = windowFor(f), n = 72000 + win + 2400;
    float* y = new float[n];
    render(w, y, n);
    double g = phaseFrequency(y, 72000, win, 2400, f);
    if(harmonics){
      double h1 = std::abs(dft(y, 72000, win, g));
      for(int k = 1; k <= 8; ++k)
        harmonics[k - 1] = 20 * log10(std::abs(dft(y, 72000, win, k * g)) / h1 + 1e-15);
    }
    delete[] y;
    WindBore::destroy(w);
    return g;
  }

  // RMS of the last 0.25 s of 3 s blown at pressure p, no noise, and its
  // change in dB from the 0.25 s ending at 2 s
  static double settled(const Blow& b, double f0, float p, double* change = nullptr){
    Blow c = b;
    c.pressure = p;
    c.noise = 0;
    WindBore* w = make(c, f0);
    size_t n = 144000, tail = 12000;
    float* y = new float[n];
    render(w, y, n);
    double r = rms(y + n - tail, tail);
    if(change)
      *change = 20 * log10((r + 1e-30) / (rms(y + 96000 - tail, tail) + 1e-30));
    delete[] y;
    WindBore::destroy(w);
    return r;
  }

  // g |Hl(w0)|: the loop gain with the reed shut (rho = 1, J = 1)
  static float boreGain(const Blow& b, double f0){
    WindBore* w = make(b, f0);
    double P = SR / f0, bp = w->getBrightnessPole(), w0 = 2 * M_PI / P;
    float h = (float)(b.reflection * (1 - bp) / sqrt(1 - 2 * bp * cos(w0) + bp * bp));
    WindBore::destroy(w);
    return h;
  }

  static bool subnormal(float x){
    return x != 0 && fabsf(x) < FLT_MIN;
  }

  // Every sample within limit, NaN and inf not: fabs_below() tests the bits, where under -ffast-math isfinite() is
  // true and a float compare can let NaN through
  static bool bounded(const float* y, size_t n, float limit = 10){
    for(size_t i = 0; i < n; ++i)
      if(!fabs_below(y[i], limit))
        return false;
    return true;
  }

  // A NaN the compiler can't see as a constant
  static float notANumber(){
    volatile float x = NAN;
    return x;
  }

  // w after a NaN setting, or with a NaN in the first block's pressure or noise: 20 blocks (which may be NaN, but
  // must end), then b's settings at f0 again, reset() and 1.5 s; the level of its last 0.25 s re a bore that had no
  // NaN, 0 if a sample was not finite
  static double recovers(WindBore* w, const Blow& b, double f0, const float* pressure, const float* noise){
    float y[32];
    bool ok = true;
    for(int k = 0; k < 20; ++k){
      w->process(pressure, noise, y, 32);
      pressure = noise = nullptr;
    }
    w->setFrequency(f0);
    w->setBrightness(b.brightness);
    w->setReflection(b.reflection);
    w->setNoise(b.noise);
    w->setJetOffset(b.jetOffset);
    w->setJetRatio(b.jetRatio);
    w->setPressure(b.pressure);
    w->setReedTable(0.7f, -0.3f); // the default
    w->reset();
    size_t n = 72000;
    float* z = new float[n];
    render(w, z, n);
    ok = ok && bounded(z, n);
    WindBore* clean = make(b, f0);
    float* c = new float[n];
    render(clean, c, n);
    double r = rms(z + n - 12000, 12000) / rms(c + n - 12000, 12000);
    WindBore::destroy(clean);
    delete[] z;
    delete[] c;
    return ok ? r : 0;
  }

  WindBoreTestPatch(){
    const Blow reed = {WindBore::REED, 0.8f, 0.5f, 0.95f, 0, 0.2f, 0.5f};
    const Blow jet = {WindBore::JET, 0.6f, 0.2f, 0.95f, 0, 0.2f, 0.5f};
    const Blow stopped = {WindBore::CLOSED_JET, 0.6f, 0.2f, 0.95f, 0, 0.2f, 0.5f};

    {
      TEST("WindBore: every semitone A1 to A6 within a few cents, reed, jet and stopped pipe");
      // up to A5 within 2 c; in the top octave a bright bell lets the
      // harmonics and the reed's corners pull the pitch a few cents either
      // way, a dark one less (limits just above the figures, all within
      // 5 c but the stopped pipe's at full pressure with a
      // bright bell, which goes sharp with the pressure as a flue pipe does
      // and is pulled most by its harmonics at the top)
      struct Case { const char* what; Blow b; float low, top; };
      Case cases[] = {
        {"pitch: reed: worst cents to A5, A5 to A6", reed, 2, 3},
        {"pitch: reed at full pressure: worst cents to A5, A5 to A6", {WindBore::REED, 1, 0.5f, 0.95f, 0, 0.2f, 0.5f}, 2, 4.5f},
        {"pitch: reed, dark: worst cents to A5, A5 to A6", {WindBore::REED, 0.8f, 0.2f, 0.95f, 0, 0.2f, 0.5f}, 2, 0.5f},
        {"pitch: jet: worst cents to A5, A5 to A6", jet, 2, 1.5f},
        {"pitch: jet at full pressure, bright: worst cents to A5, A5 to A6", {WindBore::JET, 1, 0.5f, 0.95f, 0, 0.2f, 0.5f}, 2, 3.5f},
        {"pitch: stopped: worst cents to A5, A5 to A6", stopped, 2, 2.5f},
        {"pitch: stopped at full pressure, bright: worst cents to A5, A5 to A6", {WindBore::CLOSED_JET, 1, 0.5f, 0.95f, 0, 0.2f, 0.5f}, 3, 7.5f},
      };
      for(Case& c : cases){
        double worst[2] = {0, 0};
        for(int note = 33; note <= 93; ++note){
          double f0 = noteFrequency(note);
          double e = cents(blown(c.b, f0, f0), f0);
          double& w = worst[note > 81];
          if(!(fabs(e) <= fabs(w)))
            w = e;
        }
        CHECK(fabs(worst[0]) < c.low);
        CHECK(fabs(worst[1]) < c.top);
        debugMessage(c.what, (float)worst[0], (float)worst[1]);
      }
    }

    {
      TEST("WindBore: a stopped pipe sounds an octave below the open one of the same length");
      // the open pipe at f and the stopped one at f / 2: one loop length;
      // each sounds within 5 c of its note
      double worst = 0, worstOpen = 0;
      for(double f : {110.0, 220.0, 440.0, 880.0, 1760.0}){
        WindBore* o = make(jet, f);
        WindBore* c = make(stopped, f / 2);
        CHECK_CLOSE(c->getBoreLength(), o->getBoreLength(), 1e-6f * o->getBoreLength());
        CHECK_CLOSE(c->getPeriod(), 2 * o->getPeriod(), 1e-6f * o->getPeriod());
        WindBore::destroy(o);
        WindBore::destroy(c);
        double fo = blown(jet, f, f), fc = blown(stopped, f / 2, f / 2);
        double e = cents(fc, f / 2), octave = cents(2 * fc, fo);
        CHECK(fabs(e) < 5);
        CHECK(fabs(octave) < 5);
        if(fabs(e) > fabs(worst))
          worst = e;
        if(fabs(octave) > fabs(worstOpen))
          worstOpen = octave;
        debugMessage("stopped re open: f, cents re f / 2, cents re an octave under the open", (float)f, (float)e, (float)octave);
      }
      debugMessage("stopped re open: worst cents re f / 2, re the open's octave", (float)worst, (float)worstOpen);
    }

    {
      TEST("WindBore: the reed's and the stopped pipe's odd harmonics, the jet's even ones with its offset");
      for(double f0 : {110.0, 220.0, 440.0}){
        double h[8];
        blown(reed, f0, f0, h);
        // each even harmonic well under both odd neighbours
        double margin = 1e9;
        for(int k = 2; k <= 6; k += 2)
          margin = min(margin, min(h[k - 2], h[k]) - h[k - 1]);
        CHECK(margin > 25);
        CHECK(h[2] > -20);
        debugMessage("reed: f0, 3rd dB, even below odd dB", (float)f0, (float)h[2], (float)margin);
        blown(jet, f0, f0, h);
        CHECK(h[1] > -30);
        debugMessage("jet: f0, 2nd, 3rd dB", (float)f0, (float)h[1], (float)h[2]);
        Blow edge = jet;
        edge.jetOffset = 0;
        blown(edge, f0, f0, h);
        CHECK(h[1] < -60 && h[3] < -60);
        debugMessage("jet on the edge: f0, 2nd, 4th dB", (float)f0, (float)h[1], (float)h[3]);
        // the stopped pipe, the jet off the edge: its even harmonics held
        // under the odd ones by the bore's antiresonances (the open jet's
        // 2nd is over its 3rd)
        blown(stopped, f0, f0, h);
        margin = 1e9;
        for(int k = 2; k <= 6; k += 2)
          margin = min(margin, min(h[k - 2], h[k]) - h[k - 1]);
        CHECK(margin > 10);
        CHECK(h[2] > -20);
        debugMessage("stopped: f0, 3rd dB, even below odd dB", (float)f0, (float)h[2], (float)margin);
      }
    }

    {
      TEST("WindBore: the loop gain is 1 at the threshold; under it silent, over it speaking");
      for(const Blow& b : {reed, jet, stopped}){
        for(double f0 : {110.0, 440.0}){
          WindBore* w = make(b, f0);
          float th = w->getThreshold();
          CHECK(th > 0.2f && th < 0.9f);
          CHECK_CLOSE(w->getLoopGain(th), 1.0f, 1e-4f);
          WindBore::destroy(w);
          // under it the onset's ring dies away, to rounding's -110 dB or
          // falling; over it the oscillation holds or is still growing
          double fall, hold;
          double under = settled(b, f0, 0.95f * th, &fall), over = settled(b, f0, 1.05f * th, &hold);
          CHECK(under < 1e-3 && (under < 1e-5 || fall < -6));
          CHECK(over > 1e-2 && hold > -1);
          debugMessage(b.excitation == WindBore::REED ? "reed threshold: f0, p" :
                       b.excitation == WindBore::JET ? "jet threshold: f0, p" : "stopped threshold: f0, p",
                       (float)f0, th);
          debugMessage("threshold: rms at 0.95 and 1.05 of it", (float)under, (float)over);
          debugMessage("threshold: dB a second at 0.95 and 1.05 of it", (float)fall, (float)hold);
        }
      }
      // a bore too lossy for the knee's most J, 1.11, never speaks
      {
        Blow lossy = reed;
        lossy.reflection = 0.88f;
        WindBore* w = make(lossy, 220);
        CHECK(w->getThreshold() == WindBore::NEVER);
        WindBore::destroy(w);
        double r = settled(lossy, 220, 1);
        CHECK(r < 1e-5);
        debugMessage("reed, reflection 0.88: rms at full pressure", (float)r);
      }
      // the reed shuts past its closing pressure, where the loop gain is 1
      // again; under it the bore still speaks
      WindBore* w = make(reed, 220);
      float closing = w->getClosingPressure();
      CHECK(closing > 1);
      CHECK_CLOSE(w->getLoopGain(closing), boreGain(reed, 220), 1e-4f);
      WindBore::destroy(w);
      double shut = settled(reed, 220, 1.02f * closing), open = settled(reed, 220, 1);
      CHECK(shut < 1e-5);
      CHECK(open > 0.1);
      debugMessage("reed shut: closing pressure, rms over it, rms at 1", closing, (float)shut, (float)open);
    }

    {
      TEST("WindBore: a jet a quarter period long overblows to the octave");
      Blow quarter = jet;
      quarter.jetRatio = 0.25f;
      quarter.pressure = 0.8f;
      for(double f0 : {110.0, 220.0}){
        double f = blown(quarter, f0, 2 * f0);
        CHECK(fabs(cents(f, 2 * f0)) < 20);
        debugMessage("overblown: f0, cents re 2 f0", (float)f0, (float)cents(f, 2 * f0));
      }
    }

    {
      TEST("WindBore: full pressure at extreme settings: finite, bounded, not growing, 10 minutes");
      const Blow extremes[] = {
        {WindBore::REED, 1, 1, 0.999f, 1, 0, 0.5f},
        {WindBore::REED, 1.1f, 0, 0.999f, 0, 0, 0.5f},
        {WindBore::JET, 1, 1, 0.999f, 1, 0.9f, 0.5f},
        {WindBore::JET, 1, 1, 0.999f, 0, 0, 0.05f},
        {WindBore::JET, 1.5f, 0, 0.999f, 0, -0.9f, 1},
        {WindBore::CLOSED_JET, 1, 1, 0.999f, 1, 0.9f, 0.5f},
        {WindBore::CLOSED_JET, 1, 1, 0.999f, 0, 0, 0.05f},
        {WindBore::CLOSED_JET, 1.5f, 0, 0.999f, 0, -0.9f, 1},
      };
      const size_t block = 32, minute = 60 * 48000, n = 10 * minute;
      float y[block];
      for(const Blow& b : extremes){
        for(double f0 : {30.0, 440.0, 5000.0}){
          WindBore* w = make(b, f0);
          bool finite = true;
          double peak = 0, first = 0, last = 0;
          for(size_t i = 0; i < n; i += block){
            w->generate(y, block);
            for(size_t k = 0; k < block; ++k){
              finite = finite && is_finite(y[k]);
              peak = max(peak, (double)fabsf(y[k]));
              double e = (double)y[k] * y[k];
              if(i >= minute && i < 2 * minute)
                first += e;
              if(i >= n - minute)
                last += e;
            }
          }
          double growth = 10 * log10((last + 1e-30) / (first + 1e-30));
          CHECK(finite);
          CHECK(peak < 2);
          // full breath noise wanders the level by a fraction of a dB from
          // minute to minute
          CHECK(growth < (b.noise > 0 ? 1 : 0.1));
          debugMessage("full: f0, peak, dB growth minute 10 over 2", (float)f0, (float)peak, (float)growth);
          WindBore::destroy(w);
        }
      }
    }

    {
      TEST("WindBore: silence after a note: no denormals in the output or the lines");
      for(WindBore::Excitation e : {WindBore::REED, WindBore::JET, WindBore::CLOSED_JET}){
        DelayLine<NO_INTERPOLATION>* bore = DelayLine<NO_INTERPOLATION>::create(4096);
        DelayLine<HERMITE_INTERPOLATION>* jetLine = DelayLine<HERMITE_INTERPOLATION>::create(4096 + 128);
        WindBore* w = new WindBore(SR, bore, jetLine);
        w->setExcitation(e);
        w->setFrequency(220);
        w->setNoise(0.2f);
        w->setPressure(0.9f);
        const size_t block = 32;
        float y[block];
        for(size_t i = 0; i < 48000; i += block)
          w->generate(y, block);
        w->setPressure(0);
        size_t bad = 0, nonzero = 0;
        double tail = 0;
        // 30 s of silence: the loop's decays reach float's least normal
        // (2^-126) in about 3 s
        for(size_t i = 0; i < 30 * 48000; i += block){
          w->generate(y, block);
          for(size_t k = 0; k < block; ++k){
            bad += subnormal(y[k]);
            nonzero += y[k] != 0;
            if(i >= 29 * 48000)
              tail = max(tail, (double)fabsf(y[k]));
          }
        }
        for(size_t k = 0; k < bore->getSize(); ++k)
          bad += subnormal(bore->getData()[k]);
        for(size_t k = 0; k < jetLine->getSize(); ++k)
          bad += subnormal(jetLine->getData()[k]);
        CHECK(bad == 0);
        CHECK(tail < 1e-12);
        debugMessage("silence: denormals, last second's peak", (float)bad, (float)tail);
        delete w;
        DelayLine<NO_INTERPOLATION>::destroy(bore);
        DelayLine<HERMITE_INTERPOLATION>::destroy(jetLine);
      }
    }

    {
      TEST("WindBore: block length, in-place processing and the pressure buffer do not change the output");
      for(const Blow& b0 : {reed, jet, stopped}){
        Blow b = b0;
        b.noise = 0.3f;
        size_t n = 24000;
        float* ref = new float[n];
        float* y = new float[n];
        float* pr = new float[n];
        for(size_t i = 0; i < n; ++i)
          pr[i] = b.pressure;
        WindBore* w = make(b, 196);
        // the first call's ramp from 0 makes the reference: one sample
        w->generate(ref, 1);
        render(w, ref + 1, n - 1, 32);
        WindBore::destroy(w);
        for(size_t len : {1, 7, 64, 100}){
          w = make(b, 196);
          w->generate(y, 1);
          for(size_t i = 1; i < n; i += len){
            size_t k = min(len, n - i);
            w->process(pr + i, nullptr, y + i, k);
          }
          CHECK(sameSamples(ref, y, n, 5e-6f));
          WindBore::destroy(w);
        }
        // in place: the pressure buffer is the output
        w = make(b, 196);
        w->generate(y, 1);
        memcpy(y + 1, pr + 1, (n - 1) * sizeof(float));
        for(size_t i = 1; i < n; i += 50)
          w->process(y + i, nullptr, y + i, min((size_t)50, n - i));
        CHECK(sameSamples(ref, y, n, 5e-6f));
        WindBore::destroy(w);
        // a noise buffer of the same white noise is the internal noise
        RandomSource r(0x5eed);
        float* nz = new float[n];
        for(size_t i = 0; i < n; ++i)
          nz[i] = r.nextBipolar();
        w = make(b, 196);
        w->process(nullptr, nz, y, 1);
        for(size_t i = 1; i < n; i += 32)
          w->process(pr + i, nz + i, y + i, min((size_t)32, n - i));
        CHECK(sameSamples(ref, y, n, 5e-6f));
        WindBore::destroy(w);
        delete[] nz;
        delete[] ref;
        delete[] y;
        delete[] pr;
      }
    }

    {
      TEST("WindBore: a glide moves the loop delay and lands on the new pitch");
      for(const Blow& b : {reed, jet, stopped}){
        WindBore* w = make(b, 220);
        size_t settle = 24000, glide = 48000, hold = 48000, n = settle + glide + hold;
        float* y = new float[n];
        render(w, y, settle);
        int moves = 0;
        int32_t M = w->getLoopDelay();
        for(size_t i = settle; i < n; i += 32){
          double x = min<double>((double)(i - settle) / glide, 1);
          w->setFrequency(220 * pow(1.5, x));
          int32_t m = w->getLoopDelay();
          moves += m != M;
          M = m;
          w->generate(y + i, 32);
        }
        double f = phaseFrequency(y, n - windowFor(330) - 2400, windowFor(330), 2400, 330);
        bool finite = true;
        for(size_t i = 0; i < n; ++i)
          finite = finite && is_finite(y[i]);
        CHECK(finite);
        CHECK(moves >= 10);
        CHECK(fabs(cents(f, 330)) < 3);
        debugMessage("glide: loop delay moves, cents at 330 Hz", (float)moves, (float)cents(f, 330));
        delete[] y;
        WindBore::destroy(w);
      }
    }

    {
      TEST("WindBore: breath noise sounds under the threshold; reset() silences");
      Blow b = jet;
      b.noise = 0.5f;
      b.pressure = 0.2f;
      WindBore* w = make(b, 220);
      REQUIRE(b.pressure < w->getThreshold());
      size_t n = 24000;
      float* y = new float[n];
      render(w, y, n);
      double r = rms(y + n / 2, n / 2);
      CHECK(r > 1e-4);
      w->setPressure(0);
      w->reset();
      render(w, y, n);
      // what is left is GUARD's step through the output's DC blocker
      CHECK(rms(y, n) < 1e-15);
      debugMessage("breath noise under the threshold: rms", (float)r);
      delete[] y;
      WindBore::destroy(w);
    }

    {
      TEST("WindBore: getThreshold() is NEVER with no reflection");
      for(const Blow& b : {reed, jet, stopped}){
        Blow c = b;
        c.reflection = 0;
        WindBore* w = make(c, 220);
        CHECK(w->getThreshold() == WindBore::NEVER);
        WindBore::destroy(w);
      }
    }

    {
      // NaN in is the caller's error, but a NaN setting must not make a length or a count out of range
      TEST("WindBore: a NaN setting, pressure or noise sample: no hang; valid ones and reset(): the bore speaks");
      const float nan = notANumber();
      enum { PRESSURE, BRIGHTNESS, REFLECTION, REED_TABLE, JET_RATIO, JET_OFFSET, NOISE, PRESSURE_SAMPLE,
             NOISE_SAMPLE, CASES };
      float pressure[32], noise[32];
      for(const Blow& b : {reed, jet, stopped}){
        for(int k = 0; k < CASES; ++k){
          WindBore* w = make(b, 220);
          float y[32];
          render(w, y, 32);
          for(int i = 0; i < 32; ++i){
            pressure[i] = b.pressure;
            noise[i] = 0;
          }
          switch(k){
          case PRESSURE: w->setPressure(nan); break;
          case BRIGHTNESS: w->setBrightness(nan); break;
          case REFLECTION: w->setReflection(nan); break;
          case REED_TABLE: w->setReedTable(nan, nan); break;
          case JET_RATIO: w->setJetRatio(nan); break;
          case JET_OFFSET: w->setJetOffset(nan); break;
          case NOISE: w->setNoise(nan); break;
          case PRESSURE_SAMPLE: pressure[5] = nan; break;
          case NOISE_SAMPLE: w->setNoise(0.5f); noise[5] = nan; break;
          }
          double r = recovers(w, b, 220, k == PRESSURE_SAMPLE ? pressure : nullptr, k == NOISE_SAMPLE ? noise : nullptr);
          CHECK(r > 0.5);
          if(!(r > 0.5))
            debugMessage("NaN: excitation, case, level re a clean bore", (float)b.excitation, (float)k, (float)r);
          WindBore::destroy(w);
        }
      }
    }

    {
      TEST("WindBore: hot input at extreme settings, finite and bounded");
      const size_t len = 32, n = 2 * (size_t)SR;
      float p[len], nz[len], y[len];
      bool ok = true;
      float top = 0;
      for(WindBore::Excitation e : {WindBore::REED, WindBore::JET, WindBore::CLOSED_JET}){
        for(float f : {20.0f, 1e30f}){
          for(float bright : {0.0f, 1.0f}){
            WindBore* w = WindBore::create(SR, 20);
            w->setExcitation(e);
            w->setFrequency(f);
            w->setReflection(WindBore::MAX_REFLECTION);
            w->setBrightness(bright);
            w->setReedTable(0, -0.05f); // the largest reed scale
            w->setJetRatio(0.05f);
            w->setJetOffset(0.9f);
            w->setNoise(1);
            for(size_t i = 0; i < n; i += len){
              // the pressure at +-1e30 with full-scale noise, then the noise at +-1e30 with full pressure
              for(size_t j = 0; j < len; ++j){
                p[j] = i < n / 2 ? hotSample(1e30f) : 1;
                nz[j] = i < n / 2 ? hotSample(1) : hotSample(1e30f);
              }
              w->process(p, nz, y, len);
              // u is the mouth pressure (at most 2e30 here, times the reed scale, at most 18) and the return; the
              // bore keeps at most MAX_REFLECTION of it a trip: under 1e36
              ok = ok && bounded(y, len, 1e36f);
              for(size_t j = 0; j < len; ++j)
                top = max(top, fabsf(y[j]));
            }
            if(!ok)
              debugMessage("hot: excitation, f, brightness", (float)e, f, bright);
            WindBore::destroy(w);
          }
        }
      }
      CHECK(ok);
      debugMessage("hot: log10 of the peak", log10f(top));
      // each setter at extreme finite values, the rest nominal, blown at full pressure with noise
      const float extremes[] = {1e30f, -1e30f, 0, 1e-30f};
      for(WindBore::Excitation e : {WindBore::REED, WindBore::JET, WindBore::CLOSED_JET}){
        for(int which = 0; which < 9; ++which){
          for(float v : extremes){
            WindBore* w = make({e, 1, 0.5f, 0.95f, 0.2f, 0.2f, 0.5f}, 220);
            switch(which){
            case 0: w->setFrequency(v); break;
            case 1: w->setReflection(v); break;
            case 2: w->setBrightness(v); break;
            case 3: w->setReedTable(v, -0.3f); break;
            case 4: w->setReedTable(0.7f, v); break;
            case 5: w->setJetRatio(v); break;
            case 6: w->setJetOffset(v); break;
            case 7: w->setPressure(v); break;
            case 8: w->setNoise(v); break;
            }
            bool finite = true;
            for(size_t i = 0; i < SR / 4; i += len){
              w->generate(y, len);
              finite = finite && finiteSamples(y, len);
            }
            finite = finite && is_finite(w->getLoopGain(1)) && is_finite(w->getThreshold());
            CHECK(finite);
            if(!finite)
              debugMessage("extreme setter: excitation, which, value", (float)e, (float)which, v);
            WindBore::destroy(w);
          }
        }
      }
    }
    {
      // last: a regression here hangs (the jet's chunk length from a NaN delay)
      TEST("WindBore: setFrequency(NaN): the loop and jet delays in range; the bore speaks after a valid one");
      for(const Blow& b : {reed, jet, stopped}){
        WindBore* w = make(b, 220);
        float y[32];
        render(w, y, 32);
        w->setFrequency(notANumber());
        CHECK(w->getLoopDelay() >= 1 && w->getLoopDelay() < 48000);
        CHECK(w->getJetDelay() >= 2 && w->getJetDelay() < 48000);
        double r = recovers(w, b, 220, nullptr, nullptr);
        CHECK(r > 0.5);
        if(!(r > 0.5))
          debugMessage("setFrequency(NaN): excitation, level re a clean bore", (float)b.excitation, (float)r);
        WindBore::destroy(w);
      }
    }
  }
};
