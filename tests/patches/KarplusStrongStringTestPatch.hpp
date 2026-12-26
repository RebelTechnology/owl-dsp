#include "TestPatch.hpp"
#include "KarplusStrongString.h"
#include <complex>
#include <vector>

/*
 * Unit test for KarplusStrongString and KarplusStrongStringBank (KarplusStrongString.h).
 *
 * Known answers, measured from plucked renders:
 * - pitch: every key from A0 to C8 within 1 cent of equal temperament,
 *   with and without the loss, brightness, pick and dynamics filters (the
 *   fundamental's frequency from the phase advance of its windowed DFT);
 * - decay: the fundamental's T60 is the set one, and partial k's is
 *   -3 tau(w_k) / (fs log10 |H(w_k)|) for the loop's gain and group delay
 *   (the amplitude drop of its windowed DFT);
 * - excitation: against an identical string with the filter off, partial
 *   k's amplitude is |Hc(w_k)| = 2 |sin(pi k beta)| for the pick position
 *   (notched where k beta is whole), |Hp(w_k)| for the pick direction and
 *   the dynamics' response for the level.
 * The longest decay holds its level, extreme settings under full-scale
 * noise stay finite, a NaN setting or input and a T60 of a few periods
 * leave a string that sounds again, the output does not depend on the
 * block length or on in-place processing, resetSpread() gives reset()'s
 * output (bit for bit, but for rounding in the tick() cases) while zeroing
 * a block's reads, not the lines, and the bank is the sum of its strings,
 * with the string tuned to the input ringing on after it stops.
 */
class KarplusStrongStringTestPatch : public TestPatch {
public:
  typedef std::complex<double> cd;
  // e^{jw} in double: on Cortex-M, basicmaths.h maps sin and cos to float functions, std::polar's
  // among them; the parentheses keep those macros out
  static cd expj(double w){ return cd((std::cos)(w), (std::sin)(w)); }
  static constexpr float SR = 48000;

  static double noteFrequency(int note){
    return 440.0 * pow(2.0, (note - 69) / 12.0);
  }

  // n samples of the string, in blocks of len, the input in (or none)
  static void render(KarplusStrongString* s, float* y, size_t n, size_t len = 32, const float* in = nullptr){
    for(size_t i = 0; i < n; i += len){
      size_t k = min(len, n - i);
      s->process(in ? in + i : nullptr, y + i, k);
    }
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

  // Frequency of the component near f from its phase advance over gap samples
  static double phaseFrequency(const float* y, size_t from, size_t w, size_t gap, double f){
    cd a = dft(y, from, w, f), b = dft(y, from + gap, w, f);
    double d = std::arg(b / a);
    return f + d * SR / (2 * M_PI * gap);
  }

  static double cents(double f, double ref){
    return 1200 * log2(f / ref);
  }

  // Every sample within limit, NaN and inf not: fabs_below() tests the bits, where under -ffast-math isfinite() is
  // true and a float compare can let NaN through
  static bool bounded(const float* y, size_t n, float limit = 10){
    for(size_t i = 0; i < n; ++i)
      if(!fabs_below(y[i], limit))
        return false;
    return true;
  }

  static float peakOf(const float* y, size_t n){
    float p = 0;
    for(size_t i = 0; i < n; ++i)
      p = max(p, fabsf(y[i]));
    return p;
  }

  // A NaN the compiler can't see as a constant
  static float notANumber(){
    volatile float x = NAN;
    return x;
  }

  // A window of 16 periods of f0, for partials f0 apart
  static size_t windowFor(double f0){
    return max((size_t)(16 * SR / f0), (size_t)256);
  }

  // The loop's gain and group delay at w (rad/sample), from the design's
  // filters: rho, S, the brightness pole, eta and the integer delay M,
  // which the test recovers from the period and the phase delays at w0
  struct Loop {
    double rho, S, b, eta, M;
    static double argOf(cd z){ return std::arg(z); }
    cd hd(double w) const { return rho * ((1 - S) + S * expj(-w)); }
    cd hb(double w) const { return (1 - b) / (cd(1) - b * expj(-w)); }
    cd ha(double w) const { cd z1 = expj(-w); return (eta + z1) / (cd(1) + eta * z1); }
    double gain(double w) const { return std::abs(hd(w) * hb(w)); }
    double phase(double w) const { return argOf(hd(w)) + argOf(hb(w)) + argOf(ha(w)) - w * M; }
    double groupDelay(double w) const {
      double h = 1e-6;
      double d = phase(w + h) - phase(w - h);
      // the integer part's phase can wrap; it is exactly -w M
      while(d > M_PI) d -= 2 * M_PI;
      while(d < -M_PI) d += 2 * M_PI;
      return -d / (2 * h);
    }
    static Loop of(KarplusStrongString* s, double stretch){
      Loop l;
      l.rho = s->getRho();
      l.S = 0.5 * (1 - stretch);
      l.b = s->getBrightnessPole();
      l.eta = s->getEta();
      double P = s->getPeriod();
      double w0 = 2 * M_PI / P;
      double filters = -(argOf(l.hd(w0)) + argOf(l.hb(w0)) + argOf(l.ha(w0))) / w0;
      l.M = floor(P - filters + 0.5);
      return l;
    }
  };

  struct Setting {
    float stretch, brightness, position, direction, level;
  };

  static void apply(KarplusStrongString* s, const Setting& c){
    s->setDecayStretch(c.stretch);
    s->setBrightness(c.brightness);
    s->setPickPosition(c.position);
    s->setPickDirection(c.direction);
  }

  // |partial k with the filter| / |partial k without|, the two strings the
  // same but for the change make() applies to the first
  template<class F>
  static double partialRatio(double f0, int k, F make, Setting base){
    KarplusStrongString* a = KarplusStrongString::create(SR);
    KarplusStrongString* b = KarplusStrongString::create(SR);
    a->setFrequency(f0);
    b->setFrequency(f0);
    a->setDecay(3);
    b->setDecay(3);
    apply(a, base);
    apply(b, base);
    make(a);
    a->pluck(base.level);
    b->pluck(1);
    size_t w = windowFor(f0);
    size_t from = (size_t)(0.05f * SR);
    size_t n = from + w;
    float* ya = new float[n];
    float* yb = new float[n];
    render(a, ya, n);
    render(b, yb, n);
    double r = std::abs(dft(ya, from, w, k * f0)) / std::abs(dft(yb, from, w, k * f0));
    delete[] ya;
    delete[] yb;
    KarplusStrongString::destroy(a);
    KarplusStrongString::destroy(b);
    return r;
  }

  /**
   * Note 45 (110 Hz) plucked and ringing, then brightness b0 -> b1 and
   * stretch s0 -> s1 over 1 s, a step every 32-sample block: the whole-
   * sample delay's moves, the level (RMS, dB) and the click, the peak past
   * a 10 kHz Butterworth highpass over the sweep, dB re the RMS
   */
  static int heldSweep(float b0, float b1, float s0, float s1, double& level, double& click){
    KarplusStrongString* s = KarplusStrongString::create(SR);
    s->setFrequency(110);
    s->setDecay(10);
    s->setBrightness(b0);
    s->setDecayStretch(s0);
    s->pluck();
    const size_t block = 32, settle = 24000, sweep = 48000, tail = 4800;
    size_t n = settle + sweep + tail;
    float* y = new float[n];
    render(s, y, settle, block);
    int moves = 0;
    int32_t M = s->getLoopDelay();
    for(size_t i = settle; i < settle + sweep + tail; i += block){
      double x = min<double>((double)(i - settle) / sweep, 1);
      s->setBrightness(b0 + (b1 - b0) * x);
      s->setDecayStretch(s0 + (s1 - s0) * x);
      int32_t m = s->getLoopDelay();
      moves += m != M;
      M = m;
      s->process(nullptr, y + i, block);
    }
    // the highpass: four bilinear second-order sections at 12 kHz, 48 dB
    // an octave, so the partials below 3 kHz stay under float rounding
    double k = tan(M_PI * 12000 / SR), q = M_SQRT1_2;
    double a0 = 1 / (1 + k / q + k * k);
    double b[3] = {a0, -2 * a0, a0};
    double a[2] = {2 * (k * k - 1) * a0, (1 - k / q + k * k) * a0};
    double x1[4] = {}, x2[4] = {}, h1[4] = {}, h2[4] = {}, peak = 0, power = 0;
    for(size_t i = 0; i < n; ++i){
      double h = y[i];
      for(int j = 0; j < 4; ++j){
        double o = b[0] * h + b[1] * x1[j] + b[2] * x2[j] - a[0] * h1[j] - a[1] * h2[j];
        x2[j] = x1[j];
        x1[j] = h;
        h2[j] = h1[j];
        h1[j] = o;
        h = o;
      }
      if(i >= settle){
        peak = max(peak, fabs(h));
        power += (double)y[i] * y[i];
      }
    }
    double rms = sqrt(power / (n - settle));
    level = 20 * log10(rms);
    click = 20 * log10(peak / rms);
    delete[] y;
    KarplusStrongString::destroy(s);
    return moves;
  }

  /**
   * A bowed string (McIntyre, Schumacher and Woodhouse's friction junction,
   * the hyperbolic friction curve of Smith's PASP and the STK's Bowed, its
   * width in proportion to the bow's velocity, as a bowed-string patch
   * might): the bow at 0.12 of the string at a steady 0.075, 1.5 s; the
   * pitch's error (cents) and the level's growth over the last half (dB)
   */
  static void bowed(double f0, double& cents, double& growth){
    KarplusStrongString* s = KarplusStrongString::create(SR);
    s->setFrequency(f0);
    s->setDecay(2);
    s->setBrightness(0.6f);
    s->setDecayStretch(0.3f);
    s->setPickPosition(0.12f);
    const float vb = 0.075f, shape = 0.2f;
    size_t n = (size_t)(1.5f * SR);
    float* y = new float[n];
    for(size_t i = 0; i < n; ++i){
      float dv = vb - s->readBowVelocity();
      float q = shape * fabsf(dv) / vb + 0.75f;
      q *= q;
      y[i] = s->tick(min(1 / (q * q), 1.0f) * dv);
    }
    size_t w = windowFor(f0);
    size_t from = n / 2;
    cents = KarplusStrongStringTestPatch::cents(phaseFrequency(y, from, w, w / 2, f0), f0);
    double p0 = 0, p1 = 0;
    size_t q = n / 4;
    for(size_t i = 0; i < q; ++i){
      p0 += (double)y[n / 2 + i] * y[n / 2 + i];
      p1 += (double)y[n - q + i] * y[n - q + i];
    }
    growth = 10 * log10(p1 / p0);
    delete[] y;
    KarplusStrongString::destroy(s);
  }

  KarplusStrongStringTestPatch(){
    {
      TEST("KarplusStrongString: every key A0 to C8 within 1 cent");
      const Setting settings[] = {
        {0, 1, 0, 0, 1},       // flat loss, no pick filters
        {0, 0.4f, 0.13f, 0.5f, 0.6f}, // Karplus-Strong average, dark, picked
        {1, 1, 0.5f, 0.9f, 1}, // no Hd loss, plucked mid-string, down-pick
        {0.5f, 0, 0.27f, 0, 0.3f}, // half stretch, darkest, soft
      };
      float* y = new float[200000];
      for(const Setting& c : settings){
        double worst = 0;
        int worstNote = 0;
        for(int note = 21; note <= 108; ++note){
          double f0 = noteFrequency(note);
          KarplusStrongString* s = KarplusStrongString::create(SR, 25);
          s->setFrequency(f0);
          s->setDecay(6);
          apply(s, c);
          s->pluck(c.level);
          size_t w = windowFor(f0);
          size_t gap = w / 2;
          size_t from = (size_t)(4 * SR / f0);
          size_t n = from + gap + w;
          REQUIRE(n <= 200000);
          render(s, y, n);
          double e = fabs(cents(phaseFrequency(y, from, w, gap, f0), f0));
          if(e > worst){
            worst = e;
            worstNote = note;
          }
          CHECK(e <= 1);
          KarplusStrongString::destroy(s);
        }
        debugMessage("pitch: worst |cents|, note, stretch", (float)worst, (float)worstNote, c.stretch);
      }
      delete[] y;
    }

    {
      TEST("KarplusStrongString: fundamental and partial T60 per the loop's design");
      const double notes[] = {110, 440, 1760};
      const Setting settings[] = {
        {0, 1, 0, 0, 1},
        {0.3f, 0.7f, 0, 0, 1},
        {1, 0.2f, 0, 0, 1},
      };
      const float t60 = 1.5f;
      double worstDecay = 0;
      int measuredPartials = 0, cappedStrings = 0;
      size_t n = (size_t)(1.2f * SR);
      float* y = new float[n];
      for(const Setting& c : settings){
        for(double f0 : notes){
          KarplusStrongString* s = KarplusStrongString::create(SR);
          s->setFrequency(f0);
          s->setDecay(t60);
          apply(s, c);
          s->pluck();
          render(s, y, n);
          Loop loop = Loop::of(s, c.stretch);
          size_t w = windowFor(f0);
          size_t t1 = (size_t)(4 * SR / f0);
          bool capped = s->getRho() >= KarplusStrongString::MAX_RHO;
          cappedStrings += capped;
          for(int k : {1, 2, 3, 5}){
            if(k * f0 > 0.4 * SR)
              continue;
            double wk = 2 * M_PI * k * f0 / SR;
            double expected = -3 * loop.groupDelay(wk) / (SR * log10(loop.gain(wk)));
            if(k == 1 && !capped){
              CHECK(fabs(expected / t60 - 1) < 1e-3);
            }
            // measure over a 40 dB drop, from a partial not yet 60 dB down
            size_t gap = max((size_t)(expected * SR * 40 / 60), (size_t)64);
            if(60 * (double)(t1 + w) / SR / expected > 60 || t1 + gap + w > n)
              continue;
            double drop = 20 * log10(std::abs(dft(y, t1, w, k * f0)) / std::abs(dft(y, t1 + gap, w, k * f0)));
            double measured = 60 * gap / SR / drop;
            double err = fabs(measured / expected - 1);
            CHECK(err < 0.02);
            worstDecay = max(worstDecay, err);
            measuredPartials++;
            if(err >= 0.02)
              debugMessage("decay: f0 k, T60 measured, expected", (float)(f0 * 100 + k), (float)measured, (float)expected);
          }
          KarplusStrongString::destroy(s);
        }
      }
      debugMessage("decay: worst T60 error, partials measured, strings at rho's cap",
                   (float)worstDecay, (float)measuredPartials, (float)cappedStrings);
      delete[] y;
    }

    {
      TEST("KarplusStrongString: pick position comb notches harmonics k beta whole");
      const Setting base = {0, 1, 0, 0, 1};
      for(double f0 : {220.0, 146.83}){
        for(float beta : {0.25f, 0.2f}){
          for(int k = 1; k <= 10; ++k){
            double r = partialRatio(f0, k, [beta](KarplusStrongString* s){ s->setPickPosition(beta); }, base);
            double expected = 2 * fabs(sin(M_PI * k * beta));
            if(expected < 1e-6){
              CHECK(20 * log10(r) < -40);
              if(20 * log10(r) >= -40)
                debugMessage("position: notch dB, k, beta", (float)(20 * log10(r)), (float)k, beta);
            }else{
              CHECK(fabs(20 * log10(r / expected)) < 0.2);
              if(fabs(20 * log10(r / expected)) >= 0.2)
                debugMessage("position: dB off, k, beta", (float)(20 * log10(r / expected)), (float)k, beta);
            }
          }
        }
      }
    }

    {
      TEST("KarplusStrongString: pick direction and dynamics shape the excitation");
      const Setting base = {0.5f, 0.8f, 0, 0, 1};
      double f0 = 196;
      double P = SR / f0;
      for(int k : {1, 2, 4, 8, 16}){
        double w = 2 * M_PI * k * f0 / SR;
        cd z1 = expj(-w);
        float p = 0.7f;
        double r = partialRatio(f0, k, [p](KarplusStrongString* s){ s->setPickDirection(p); }, base);
        double expected = std::abs((1 - (double)p) / (cd(1) - (double)p * z1));
        CHECK(fabs(20 * log10(r / expected)) < 0.1);
        Setting soft = base;
        soft.level = 0.3f;
        r = partialRatio(f0, k, [](KarplusStrongString*){}, soft);
        double lp = exp(-2 * M_PI / P);
        double L = soft.level;
        expected = std::abs((double)pow(L, double(4) / 3) + (1 - L) * (1 - lp) / (cd(1) - lp * z1));
        CHECK(fabs(20 * log10(r / expected)) < 0.1);
        if(fabs(20 * log10(r / expected)) >= 0.1)
          debugMessage("dynamics: k, ratio, expected", (float)k, (float)r, (float)expected);
      }
    }

    {
      TEST("KarplusStrongString: the longest decay holds its level for 30 s");
      for(double f0 : {55.0, 440.0, 3520.0}){
        KarplusStrongString* s = KarplusStrongString::create(SR);
        s->setFrequency(f0);
        s->setDecay(0);
        s->setDecayStretch(1);
        s->pluck();
        size_t w = windowFor(f0);
        float* y = new float[w];
        float* skip = new float[4800];
        render(s, y, w);
        double a = std::abs(dft(y, 0, w, f0));
        for(int i = 0; i < 300; ++i)
          render(s, skip, 4800);
        render(s, y, w);
        double b = std::abs(dft(y, 0, w, f0));
        double change = 20 * log10(b / a);
        // rho's cap and the filters' loss at w0, once per loop delay
        Loop loop = Loop::of(s, 1);
        double w0 = 2 * M_PI * f0 / SR;
        double expected = 20 * log10(loop.gain(w0)) * SR / loop.groupDelay(w0) * (30 + (double)w / SR);
        CHECK(change <= 0.01);
        CHECK(fabs(change - expected) < 0.05);
        debugMessage("lossless: f0, dB change, expected", (float)f0, (float)change, (float)expected);
        delete[] y;
        delete[] skip;
        KarplusStrongString::destroy(s);
      }
    }

    {
      TEST("KarplusStrongString: finite under full-scale noise at extreme settings");
      size_t n = 10 * (size_t)SR;
      float* in = new float[n];
      float* y = new float[n];
      uint32_t seed = 1;
      for(size_t i = 0; i < n; ++i){
        seed = seed * 1664525u + 1013904223u;
        in[i] = (int32_t)seed * (1.0f / 2147483648.0f);
      }
      const float freqs[] = {20, 27.5f, 1000, 12000, 30000};
      for(float f : freqs){
        for(float stretch : {0.0f, 1.0f}){
          for(float bright : {0.0f, 1.0f}){
            KarplusStrongString* s = KarplusStrongString::create(SR, 20);
            s->setFrequency(f);
            s->setDecay(10);
            s->setDecayStretch(stretch);
            s->setBrightness(bright);
            s->setPickPosition(0.5f);
            s->setPickDirection(0.95f);
            render(s, y, n, 32, in);
            bool finite = true;
            double peak = 0;
            for(size_t i = 0; i < n; ++i){
              finite = finite && is_finite(y[i]);
              peak = max(peak, (double)fabsf(y[i]));
            }
            CHECK(finite);
            if(!finite || peak >= 1e5)
              debugMessage("noise: f, stretch, brightness", f, stretch, bright);
            // the steady resonance gain of a 10 s T60 loop is at most ~1/(1 - g)
            CHECK(peak < 1e5);
            CHECK(s->getFrequency() <= SR / 4);
            KarplusStrongString::destroy(s);
          }
        }
      }
      delete[] in;
      delete[] y;
    }

    {
      TEST("KarplusStrongString: a T60 of a few periods at a low note stays finite; then a longer one sounds");
      float y[64];
      for(float f : {20.0f, 55.0f}){
        for(float t60 : {1e-6f, 1e-4f, 1e-3f}){
          for(float stretch : {0.0f, 0.5f}){
            KarplusStrongString* s = KarplusStrongString::create(SR, 20);
            s->setFrequency(f);
            s->setDecayStretch(stretch);
            s->pluck(1);
            s->generate(y, 64);
            s->setDecay(t60);
            bool ok = fabs_below(s->getRho(), 1) && fabs_below(s->getEta(), 1);
            for(int b = 0; b < 20; ++b){
              s->generate(y, 64);
              ok = ok && bounded(y, 64);
            }
            s->setDecay(2);
            s->pluck(1);
            float pk = 0;
            for(int b = 0; b < 100; ++b){
              s->generate(y, 64);
              ok = ok && bounded(y, 64);
              pk = max(pk, peakOf(y, 64));
            }
            CHECK(ok);
            CHECK(pk > 0.01f);
            if(!ok || !(pk > 0.01f))
              debugMessage("short decay: f, T60, stretch", f, t60, stretch);
            KarplusStrongString::destroy(s);
          }
        }
      }
    }

    {
      // NaN in is the caller's error, but a NaN setting must not make a length, a count or a read point out of range
      TEST("KarplusStrongString: a NaN setting, velocity or input sample: no hang; valid ones and reset(): it sounds");
      const float nan = notANumber();
      float in[64], y[64];
      enum { BRIGHTNESS, DIRECTION, VELOCITY, FREQUENCY, STRETCH, POSITION, LEVEL, DECAY, INPUT, CASES };
      for(int k = 0; k < CASES; ++k){
        KarplusStrongString* s = KarplusStrongString::create(SR, 20);
        s->setFrequency(220);
        s->setDecay(1);
        s->pluck(1);
        s->generate(y, 64);
        memset(in, 0, sizeof(in));
        switch(k){
        case BRIGHTNESS: s->setBrightness(nan); break;
        case DIRECTION: s->setPickDirection(nan); break;
        case FREQUENCY: s->setFrequency(nan); break;
        case STRETCH: s->setDecayStretch(nan); break;
        case POSITION: s->setPickPosition(nan); break;
        case LEVEL: s->setLevel(nan); break;
        case DECAY: s->setDecay(nan); break;
        case INPUT: in[3] = nan; break;
        }
        s->pluck(k == VELOCITY ? nan : 1);
        for(int b = 0; b < 20; ++b){
          s->process(in, y, 64);
          in[3] = 0;
        }
        // a read point from the settings: NaN too
        s->readTap(s->getPeriod());
        float bowed[64];
        s->processBowed([](float v){ return 0.1f * v; }, nullptr, bowed, 64);
        s->setBrightness(0.5f);
        s->setPickDirection(0.3f);
        s->setFrequency(220);
        s->setDecayStretch(0.5f);
        s->setPickPosition(0.2f);
        s->setDecay(1);
        s->setLevel(1);
        s->reset();
        s->pluck(1);
        bool ok = true;
        float pk = 0;
        for(int b = 0; b < 50; ++b){
          s->generate(y, 64);
          ok = ok && bounded(y, 64);
          pk = max(pk, peakOf(y, 64));
        }
        CHECK(ok);
        CHECK(pk > 0.01f);
        if(!ok || !(pk > 0.01f))
          debugMessage("NaN: case, peak after valid settings", (float)k, pk);
        KarplusStrongString::destroy(s);
      }
    }

    {
      TEST("KarplusStrongString: block length and in-place processing do not change the output");
      size_t n = 9600;
      float* in = new float[n];
      for(size_t i = 0; i < n; ++i)
        in[i] = i < 300 ? sinf(0.05f * i) : 0;
      float* ref = new float[n];
      float* y = new float[n];
      KarplusStrongString* s = KarplusStrongString::create(SR);
      s->setFrequency(311);
      s->setPickPosition(0.21f);
      s->setPickDirection(0.4f);
      s->setBrightness(0.6f);
      s->setDecayStretch(0.3f);
      s->setSeed(7);
      s->pluck(0.8f);
      render(s, ref, n, 32, in);
      for(size_t len : {1, 7, 64, 128}){
        s->reset();
        s->setSeed(7);
        s->pluck(0.8f);
        render(s, y, n, len, in);
        CHECK(sameSamples(ref, y, n, 1e-6f));
      }
      s->reset();
      s->setSeed(7);
      s->pluck(0.8f);
      memcpy(y, in, n * sizeof(float));
      render(s, y, n, 32, y);
      CHECK(sameSamples(ref, y, n, 1e-6f));
      delete[] in;
      delete[] ref;
      delete[] y;
      KarplusStrongString::destroy(s);
    }

    {
      TEST("KarplusStrongString: tick() is process(), sample for sample");
      size_t n = 9600;
      float* in = new float[n];
      for(size_t i = 0; i < n; ++i)
        in[i] = i < 300 ? sinf(0.05f * i) : 0;
      float* ref = new float[n];
      KarplusStrongString* s = KarplusStrongString::create(SR);
      s->setFrequency(311);
      s->setPickPosition(0.21f);
      s->setPickDirection(0.4f);
      s->setBrightness(0.6f);
      s->setDecayStretch(0.3f);
      s->setSeed(7);
      s->pluck(0.8f);
      render(s, ref, n, 32, in);
      s->reset();
      s->setSeed(7);
      s->pluck(0.8f);
      double worst = 0;
      for(size_t i = 0; i < n; ++i){
        // the same-sample reads leave the sample as it was
        if(i % 3 == 0){
          s->readReturn();
          s->readTap(40);
          s->readPickTap();
        }
        worst = max(worst, fabs((double)s->tick(in[i]) - ref[i]));
      }
      // bit for bit at -O2; -O3 -ffast-math rounds the two paths differently, by a few 1e-7 of the peak
      double peak = peakOf(ref, n);
      CHECK(bounded(ref, n, 100));
      CHECK(peak > 0.01);
      CHECK(worst <= 1e-5 * peak);
      if(worst != 0)
        debugMessage("tick: worst difference from process(), re the peak", (float)(worst / peak));
      delete[] in;
      delete[] ref;
      KarplusStrongString::destroy(s);
    }

    {
      TEST("KarplusStrongString: same-sample reads: the return, the tap and the pick comb");
      // flat filters (stretch 1, brightness 1): the line holds rho y, the
      // filters' delay ~0, so readTap(d) is rho y[n - d] interpolated
      KarplusStrongString* s = KarplusStrongString::create(SR);
      s->setFrequency(480);
      s->setDecay(2);
      s->setDecayStretch(1);
      s->setBrightness(1);
      s->setPickPosition(0.25f);
      REQUIRE(fabsf(s->getPeriod() - 100) < 1e-3f);
      CHECK_CLOSE(s->getPickDelay(), 25.0f, 1e-4f);
      const float rho = s->getRho();
      size_t n = 4800;
      std::vector<double> y(n), x(n);
      double worstTap = 0, worstPick = 0;
      uint32_t seed = 3;
      for(size_t i = 0; i < n; ++i){
        seed = seed * 1664525u + 1013904223u;
        x[i] = i < 600 ? (int32_t)seed * (1.0 / 2147483648.0) : 0;
        double t = s->readReturn();
        double c = s->readPickTap();
        if(i >= 200){
          for(float d : {2.0f, 17.0f, 37.25f, 61.5f, 99.0f}){
            int k = (int)d;
            double f = d - k;
            double want = rho * (y[i - k] + f * (y[i - k - 1] - y[i - k]));
            worstTap = max(worstTap, fabs(s->readTap(d) - want));
          }
        }
        worstPick = max(worstPick, fabs(c - (i >= 25 ? x[i - 25] : 0.0)));
        s->tick((float)x[i]);
        // the loop's own signal, before the output's DC blocker
        y[i] = x[i] - c + t;
      }
      CHECK(worstTap < 1e-6);
      CHECK(worstPick < 1e-6);
      debugMessage("reads: worst tap, pick tap error", (float)worstTap, (float)worstPick);
      KarplusStrongString::destroy(s);

      // a dark, lossy loop: at the mode the tap is the loop d samples back
      // after Hd and Hb, |Hd Hb| y(n - d)
      s = KarplusStrongString::create(SR);
      double f0 = 220;
      s->setFrequency(f0);
      s->setDecay(0.3f);
      s->setDecayStretch(0.2f);
      s->setBrightness(0.25f);
      Loop loop = Loop::of(s, 0.2);
      double w0 = 2 * M_PI * f0 / SR;
      double g = loop.gain(w0);
      n = 24000;
      y.assign(n, 0);
      double worst = 0, level = 0;
      for(size_t i = 0; i < n; ++i){
        double e = 0.01 * sin(w0 * i);
        double t = s->readReturn();
        if(i >= 12000){
          for(float d : {60.0f, 150.5f, 218.0f}){
            int k = (int)d;
            double f = d - k;
            double want = g * (y[i - k] + f * (y[i - k - 1] - y[i - k]));
            worst = max(worst, fabs(s->readTap(d) - want));
          }
          level = max(level, fabs(y[i - 1]));
        }
        s->tick((float)e);
        y[i] = e + t;
      }
      CHECK(worst / level < 5e-4);
      debugMessage("reads: dark loop, tap error re the level", (float)(worst / level));
      KarplusStrongString::destroy(s);
    }

    {
      TEST("KarplusStrongString: setters batch into one design, the same as one at a time");
      KarplusStrongString* a = KarplusStrongString::create(SR);
      KarplusStrongString* b = KarplusStrongString::create(SR);
      for(KarplusStrongString* s : {a, b}){
        s->setFrequency(196);
        s->pluck();
      }
      float ya[64], yb[64];
      a->generate(ya, 64);
      b->generate(yb, 64);
      // a: each setter's design taken before the next; b: all four at once
      a->setFrequency(207.65f);
      a->getRho();
      a->setDecay(3);
      a->getRho();
      a->setDecayStretch(0.7f);
      a->getRho();
      a->setBrightness(0.35f);
      a->getRho();
      b->setFrequency(207.65f);
      b->setDecay(3);
      b->setDecayStretch(0.7f);
      b->setBrightness(0.35f);
      CHECK_EQUAL(a->getRho(), b->getRho());
      CHECK_EQUAL(a->getEta(), b->getEta());
      CHECK_EQUAL(a->getBrightnessPole(), b->getBrightnessPole());
      CHECK(a->getLoopDelay() == b->getLoopDelay());
      size_t n = 4800;
      float* ra = new float[n];
      float* rb = new float[n];
      render(a, ra, n);
      render(b, rb, n);
      double worst = 0;
      for(size_t i = 0; i < n; ++i)
        worst = max(worst, fabs((double)ra[i] - rb[i]));
      // the designs differ only in the allpass's warm-up, below -120 dB
      CHECK(worst < 1e-6);
      delete[] ra;
      delete[] rb;
      KarplusStrongString::destroy(a);
      KarplusStrongString::destroy(b);
    }

    {
      TEST("KarplusStrongString: a held note's brightness and stretch sweeps do not click");
      // a low, dark note ringing on; each sweep moves the loop's whole-sample
      // delay (once for stretch, 16 times for the others). The partials sit
      // below 3 kHz, so what passes the highpass is the sweep's steps: a
      // whole-sample move clicked at -37 to -42 dB before the allpass's
      // warm-up; what is left is the coefficients' step every block, there
      // with the delay fixed too (limits just above the figures)
      struct Sweep { const char* what; float b0, b1, s0, s1, max; };
      const Sweep sweeps[] = {
        {"click: brightness: moves, dB, level dB", 0.1f, 0.4f, 0.3f, 0.3f, -70},
        {"click: stretch: moves, dB, level dB", 0.35f, 0.35f, 0.0f, 1.0f, -100},
        {"click: both: moves, dB, level dB", 0.4f, 0.1f, 1.0f, 0.0f, -75},
      };
      for(const Sweep& sw : sweeps){
        double level, click;
        int moves = heldSweep(sw.b0, sw.b1, sw.s0, sw.s1, level, click);
        CHECK(moves >= 1);
        CHECK(click < sw.max);
        debugMessage(sw.what, (float)moves, (float)click, (float)level);
      }
    }

    {
      TEST("KarplusStrongString: a friction bow through the same-sample reads");
      // the stick-slip settles on the loop's tuning; at the highest notes
      // slips locked to whole samples pull it by a few cents
      for(double f0 : {55.0, 220.0, 880.0}){
        double cents, growth;
        bowed(f0, cents, growth);
        CHECK(fabs(cents) < 3);
        CHECK(fabs(growth) < 0.5);
        debugMessage("bow: f0, cents, dB growth over the second half", (float)f0, (float)cents, (float)growth);
      }
    }

    {
      TEST("KarplusStrongString: processBowed() is the per-sample bow, sample for sample");
      // the bow's contact ramping in, an input, a pluck, a pitch move every
      // few blocks and a resetSpread() start; the comb off, at the bridge
      // (2 samples, chunks of one) and mid-string; odd blocks. The junction
      // is affine in v, so the two paths differ only by rounding (the
      // compiler may fuse multiply-adds differently in each), which the
      // lossy loop doesn't amplify; any read, order or state update that
      // differs shows up at the signal's level.
      const float positions[] = {0, 0.01f, 0.12f, 0.4f};
      const size_t blockSizes[] = {32, 37, 1};
      double worst = 0, peak = 0;
      for(double f0 : {55.0, 440.0, 3520.0}){
        for(float beta : positions){
          for(size_t bs : blockSizes){
            KarplusStrongString* a = KarplusStrongString::create(SR);
            KarplusStrongString* b = KarplusStrongString::create(SR);
            KarplusStrongString* both[2] = {a, b};
            for(KarplusStrongString* s : both){
              s->setFrequency(f0);
              s->setDecay(2);
              s->setBrightness(0.6f);
              s->setDecayStretch(0.3f);
              s->setPickPosition(beta);
              s->setPickDirection(0.2f);
              s->setSeed(11);
              s->resetSpread();
              s->pluck(0.5f);
            }
            float ca = 0, cb = 0;
            auto bow = [](float c, float v){
              return 0.5f * c * (0.075f - v);
            };
            const size_t n = 4800;
            float in[37], ref[37], y[37];
            for(size_t i0 = 0, block = 0; i0 < n; i0 += bs, ++block){
              if(block % 7 == 6){
                float f = (float)f0 * (block % 2 ? 1.06f : 1.0f);
                a->setFrequency(f);
                b->setFrequency(f);
              }
              for(size_t i = 0; i < bs; ++i)
                in[i] = 0.01f * sinf(0.03f * (i0 + i));
              for(size_t i = 0; i < bs; ++i){
                ca += 0.01f * (1 - ca);
                ref[i] = a->tick(in[i] + bow(ca, a->readBowVelocity()));
              }
              b->processBowed([&](float v){
                cb += 0.01f * (1 - cb);
                return bow(cb, v);
              }, in, y, bs);
              for(size_t i = 0; i < bs; ++i){
                worst = max(worst, fabs((double)y[i] - ref[i]));
                peak = max(peak, fabs((double)ref[i]));
              }
            }
            KarplusStrongString::destroy(a);
            KarplusStrongString::destroy(b);
          }
        }
      }
      CHECK(peak > 0.01);
      CHECK(worst <= 1e-4 * peak);
      debugMessage("processBowed: worst difference re the peak, ppm", (float)(1e6 * worst / peak));
    }

    {
      TEST("KarplusStrongString: processBowed() bows as the per-sample bow does");
      // the friction bow is chaotic: rounding moves its slips, so the two
      // paths are compared by the note's pitch and level, not sample by sample
      const size_t blockSizes[] = {32, 37};
      double worstCents = 0, worstDb = 0;
      for(double f0 : {55.0, 220.0, 880.0}){
        for(size_t bs : blockSizes){
          KarplusStrongString* a = KarplusStrongString::create(SR);
          KarplusStrongString* b = KarplusStrongString::create(SR);
          KarplusStrongString* both[2] = {a, b};
          for(KarplusStrongString* s : both){
            s->setFrequency(f0);
            s->setDecay(2);
            s->setBrightness(0.6f);
            s->setDecayStretch(0.3f);
            s->setPickPosition(0.12f);
          }
          auto bow = [](float v){
            const float vb = 0.075f, dv = vb - v;
            float q = 0.2f * fabsf(dv) / vb + 0.75f;
            q *= q;
            return min(1 / (q * q), 1.0f) * dv;
          };
          const size_t n = (size_t)(1.5f * SR) / bs * bs;
          float* ya = new float[n];
          float* yb = new float[n];
          for(size_t i = 0; i < n; ++i)
            ya[i] = a->tick(bow(a->readBowVelocity()));
          for(size_t i = 0; i < n; i += bs)
            b->generateBowed(bow, yb + i, bs);
          size_t w = windowFor(f0), from = n / 2;
          double fa = phaseFrequency(ya, from, w, w / 2, f0);
          double fb = phaseFrequency(yb, from, w, w / 2, f0);
          double pa = 0, pb = 0;
          for(size_t i = from; i < n; ++i){
            pa += (double)ya[i] * ya[i];
            pb += (double)yb[i] * yb[i];
          }
          CHECK(pa > 0 && pb > 0);
          worstCents = max(worstCents, (double)fabs(cents(fb, fa)));
          worstDb = max(worstDb, (double)fabs(10 * log10(pb / pa)));
          delete[] ya;
          delete[] yb;
          KarplusStrongString::destroy(a);
          KarplusStrongString::destroy(b);
        }
      }
      CHECK(worstCents < 2);
      CHECK(worstDb < 0.5);
      debugMessage("processBowed: friction bow, millicents, mdB apart", (float)(1e3 * worstCents), (float)(1e3 * worstDb));
    }

    {
      TEST("KarplusStrongString: resetSpread() is reset() for the next note, its zeroing spread over blocks");
      // Two strings on lines of their own, both lines full of large
      // values; then one reset(), the other resetSpread(), and the same
      // next note (the cases below). The outputs must be bit-identical
      // (within rounding for the tick() cases).
      const size_t n = 12000;
      float* in = new float[n];
      for(size_t i = 0; i < n; ++i)
        in[i] = i < 400 ? sinf(0.03f * i) : 0;
      float* ya = new float[n];
      float* yb = new float[n];
      DelayLine<NO_INTERPOLATION>* lines[2];
      DelayLine<HERMITE_INTERPOLATION>* picks[2];
      KarplusStrongString* s[2];
      for(int k = 0; k < 2; ++k){
        lines[k] = DelayLine<NO_INTERPOLATION>::create((size_t)ceilf(SR / 20) + 8 + KarplusStrongString::WARM);
        picks[k] = DelayLine<HERMITE_INTERPOLATION>::create(lines[k]->getSize() / 2 + 32 + 4);
        s[k] = new KarplusStrongString(SR, lines[k], picks[k]);
      }
      auto zeros = [](float* d, size_t size){
        size_t z = 0;
        for(size_t i = 0; i < size; ++i)
          z += d[i] == 0;
        return z;
      };
      // rung, then the lines filled with values so large that a stale read
      // shows in the output however small its weight (the allpass warm-up's
      // oldest sample, a Hermite tap's far point)
      auto dirty = [&](int k){
        KarplusStrongString* t = s[k];
        t->setFrequency(23);
        t->setPickPosition(0.45f);
        t->setDecay(0);
        t->setDecayStretch(0);
        t->setBrightness(1);
        t->setPickDirection(0);
        float noise[64], out[64];
        uint32_t r = 99;
        for(size_t i = 0; i < 8192; i += 64){
          for(size_t j = 0; j < 64; ++j){
            r = r * 1664525u + 1013904223u;
            noise[j] = (int32_t)r * (1.0f / 2147483648.0f);
          }
          t->process(noise, out, 64);
        }
        float* d = lines[k]->getData();
        for(size_t i = 0; i < lines[k]->getSize(); ++i)
          d[i] = (i & 1 ? 1e15f : -1e15f) * (1 + i % 7);
        d = picks[k]->getData();
        for(size_t i = 0; i < picks[k]->getSize(); ++i)
          d[i] = (i & 1 ? -1e15f : 1e15f) * (1 + i % 5);
      };
      // PLUCK: a 20 Hz note (the longest read); SAME: the dirtying note's
      // settings, so no redesign warms the allpass; BEND: down to 20 Hz and
      // up to 2 kHz in calls of 1 to 200 samples (the read point jumping
      // both ways, redesigns warming the allpass); BOW, at 23 Hz too, every
      // other block a tick() alone, with a tap at the full period and the
      // pick point jumping back; TAP, the same a sample at a time with only
      // the tap at the full period (the stale span's last sample read
      // last); TWICE: a second reset a few blocks in
      enum { PLUCK, SAME, BEND, BOW, TAP, TWICE };
      // reset() for spread < 0, resetSpread() for DEFAULT, else
      // resetSpread(spread, spread)
      const int DEFAULT = 1000;
      auto restart = [&](KarplusStrongString* t, int spread){
        if(spread < 0)
          t->reset();
        else if(spread == DEFAULT)
          t->resetSpread();
        else
          t->resetSpread(spread, spread);
      };
      // the next note on t after its reset: y, n samples
      auto note = [&](KarplusStrongString* t, int spread, int how, float* y){
        restart(t, spread);
        if(how != SAME && how != BOW && how != TAP){
          t->setDecay(3);
          t->setDecayStretch(0.2f);
          t->setBrightness(0.7f);
          t->setPickDirection(0.3f);
          t->setPickPosition(how == BEND ? 0.13f : 0.37f);
          t->setFrequency(how == BEND ? 400 : 20);
        }
        t->setSeed(5);
        t->pluck(0.9f);
        const size_t lens[] = {32, 1, 7, 200, 32, 64};
        size_t i = 0, b = 0;
        while(i < n){
          size_t len = how == BEND ? lens[b % 6] : 32;
          len = min(len, n - i);
          if(how == BEND){
            float x = (float)i / n;
            t->setFrequency(x < 0.3f ? 400 * powf(20.0f / 400, x / 0.3f) : 20 * powf(100.0f, (x - 0.3f) / 0.7f));
            t->setBrightness(0.5f + 0.4f * x);
          }
          if(how == TWICE && b == 3){
            restart(t, spread);
            t->setFrequency(31);
            t->pluck(0.7f);
          }
          if(how == TAP){
            for(size_t j = 0; j < len; ++j)
              y[i + j] = t->tick(0.01f * t->readTap(t->getPeriod()) + in[i + j]);
          }else if(how == BOW){
            // further back than the samples written since the reset
            if(b == 1)
              t->setPickPosition(0.47f);
            if(b == 2)
              t->setPickPosition(0.5f);
            for(size_t j = 0; j < len; ++j){
              if(b & 1){
                y[i + j] = t->tick(in[i + j]);
                continue;
              }
              float dv = 0.075f - t->readBowVelocity();
              float q = 0.2f * fabsf(dv) * (1 / 0.075f) + 0.75f;
              q *= q;
              // the tap at the full period, and the input
              y[i + j] = t->tick(std::min(1 / (q * q), 1.0f) * dv + 0.01f * t->readTap(t->getPeriod()) + in[i + j]);
            }
          }else{
            t->process(in + i, y + i, len);
          }
          if(spread == DEFAULT && how == PLUCK && i == 0){
            // the first block zeroes its reads, not the line
            size_t zl = zeros(lines[1]->getData(), lines[1]->getSize());
            size_t zp = zeros(picks[1]->getData(), picks[1]->getSize());
            CHECK(zl <= 64 * KarplusStrongString::SPREAD + 128);
            CHECK(zp <= 64 * KarplusStrongString::SPREAD + 128);
            debugMessage("resetSpread: samples zeroed by the 20 Hz note's first block, loop and pick line", (float)zl, (float)zp);
          }
          // 4096-float lines clean within 3 blocks of 32 a tick() at a time
          if(spread == DEFAULT && how == TAP && b == 2){
            CHECK(!t->isSpreading());
          }
          i += len;
          ++b;
        }
      };
      // the defaults, the reads' zeroing alone (0, with nothing zeroed
      // ahead), and a spread slower than the reads move
      for(int spread : {DEFAULT, 0, 1}){
        for(int how : {PLUCK, SAME, BEND, BOW, TAP, TWICE}){
          dirty(0);
          dirty(1);
          CHECK(zeros(lines[1]->getData(), lines[1]->getSize()) == 0);
          CHECK(zeros(picks[1]->getData(), picks[1]->getSize()) == 0);
          note(s[0], -1, how, ya);
          note(s[1], spread, how, yb);
          if(how == BOW || how == TAP){
            // tick(): bit for bit at -O2; -O3 -ffast-math rounds the two strings' paths differently, by a few
            // 1e-7 of the peak. A stale 1e15 read shows far above this.
            double worst = 0, peak = peakOf(ya, n);
            for(size_t i = 0; i < n; ++i)
              worst = max(worst, fabs((double)ya[i] - yb[i]));
            CHECK(bounded(ya, n, 100) && bounded(yb, n, 100));
            CHECK(peak > 0.01);
            CHECK(worst <= 1e-5 * peak);
            if(worst != 0)
              debugMessage("resetSpread: spread, case, worst difference re the peak", (float)spread, (float)how,
                           (float)(worst / peak));
          }else{
            CHECK(sameSamples(ya, yb, n, 1e-6f));
            if(memcmp(ya, yb, n * sizeof(float)) != 0){
              size_t i = 0;
              while(ya[i] == yb[i])
                ++i;
              debugMessage("resetSpread: spread, case, first sample differing", (float)spread, (float)how, (float)i);
            }
          }
          // a line's length of samples overwrites what was left
          CHECK(!s[1]->isSpreading());
        }
      }
      delete[] in;
      delete[] ya;
      delete[] yb;
      KarplusStrongString::destroy(s[0]);
      KarplusStrongString::destroy(s[1]);
    }

    {
      TEST("KarplusStrongStringBank: the sum of its strings; the tuned string rings on");
      const float freqs[] = {220, 293.66f, 311.13f};
      KarplusStrongStringBank* bank = KarplusStrongStringBank::create(SR, 3, 20, 64);
      KarplusStrongString* single[3];
      for(int k = 0; k < 3; ++k){
        bank->getString(k)->setFrequency(freqs[k]);
        bank->getString(k)->setDecay(2);
        single[k] = KarplusStrongString::create(SR, 20);
        single[k]->setFrequency(freqs[k]);
        single[k]->setDecay(2);
      }
      bank->setCoupling(0.01f);
      bank->setOutputGain(0.5f);
      size_t on = 24000, n = 72000;
      float* in = new float[n];
      for(size_t i = 0; i < n; ++i)
        in[i] = i < on ? sinf(2 * (float)M_PI * 220 * i / SR) : 0;
      float* y = new float[n];
      // in 100-sample calls: more than maxBlock, so chunked
      for(size_t i = 0; i < n; i += 100)
        bank->process(in + i, y + i, min((size_t)100, n - i));
      float* sum = new float[n];
      float* feed = new float[100];
      float* tmp = new float[100];
      for(size_t i = 0; i < n; i += 64){
        size_t len = min((size_t)64, n - i);
        memset(sum + i, 0, len * sizeof(float));
        for(size_t j = 0; j < len; ++j)
          feed[j] = 0.01f * in[i + j];
        for(int k = 0; k < 3; ++k){
          single[k]->process(feed, tmp, len);
          for(size_t j = 0; j < len; ++j)
            sum[i + j] += 0.5f * tmp[j];
        }
      }
      CHECK(memcmp(sum, y, n * sizeof(float)) == 0);
      size_t w = windowFor(220);
      double a220 = std::abs(dft(y, on + 4800, w, 220));
      double a294 = std::abs(dft(y, on + 4800, w, 293.66));
      double a311 = std::abs(dft(y, on + 4800, w, 311.13));
      CHECK(20 * log10(a220 / a294) > 30);
      CHECK(20 * log10(a220 / a311) > 30);
      debugMessage("bank: 220 over 294 and 311 Hz after the input, dB",
                   (float)(20 * log10(a220 / a294)), (float)(20 * log10(a220 / a311)));
      // in place
      bank->reset();
      memcpy(sum, in, n * sizeof(float));
      for(size_t i = 0; i < n; i += 100)
        bank->process(sum + i, sum + i, min((size_t)100, n - i));
      CHECK(memcmp(sum, y, n * sizeof(float)) == 0);
      delete[] in;
      delete[] y;
      delete[] sum;
      delete[] feed;
      delete[] tmp;
      for(int k = 0; k < 3; ++k)
        KarplusStrongString::destroy(single[k]);
      KarplusStrongStringBank::destroy(bank);
    }

    {
      TEST("KarplusStrongString: hot input at extreme settings, finite and bounded");
      const size_t len = 64, n = 2 * (size_t)SR;
      float in[len], y[len];
      bool ok = true;
      float top = 0;
      for(float f : {20.0f, 1000.0f, SR / 4, 1e30f}){
        for(float stretch : {0.0f, 1.0f}){
          KarplusStrongString* s = KarplusStrongString::create(SR, 20);
          s->setFrequency(f);
          s->setDecay(0); // the longest: rho = MAX_RHO
          s->setDecayStretch(stretch);
          s->setBrightness(1);
          s->setPickPosition(0.5f);
          s->setPickDirection(KarplusStrongString::MAX_PICK_DIRECTION);
          s->pluck(1);
          for(size_t i = 0; i < n; i += len){
            for(size_t j = 0; j < len; ++j)
              in[j] = i < n / 2 ? hotSample(1e6f) : 1e6f; // noise, then DC
            s->process(in, y, len);
            // the loop's gain is at most MAX_RHO, so its resonance at most 1 / (1 - MAX_RHO) = 1e6 times the input,
            // times the excitation's and the DC blocker's gains of a few: under 1e13 for 1e6
            ok = ok && bounded(y, len, 1e13f);
            top = max(top, peakOf(y, len));
          }
          if(!ok)
            debugMessage("hot: f, stretch", f, stretch);
          KarplusStrongString::destroy(s);
        }
      }
      CHECK(ok);
      debugMessage("hot: log10 of the peak", log10f(top));
      // each setter and the velocity at extreme finite values, the rest nominal, under full-scale noise
      const float extremes[] = {1e30f, -1e30f, 0, 1e-30f};
      for(int which = 0; which < 8; ++which){
        for(float v : extremes){
          KarplusStrongString* s = KarplusStrongString::create(SR, 20);
          s->setFrequency(220);
          s->setDecay(1);
          s->setPickPosition(0.2f);
          switch(which){
          case 0: s->setFrequency(v); break;
          case 1: s->setDecay(v); break;
          case 2: s->setDecayStretch(v); break;
          case 3: s->setBrightness(v); break;
          case 4: s->setPickPosition(v); break;
          case 5: s->setPickDirection(v); break;
          }
          s->pluck(which == 7 ? v : 1);
          if(which == 6)
            s->setLevel(v); // after the pluck, which sets the level to its velocity
          bool finite = true;
          for(size_t i = 0; i < SR / 4; i += len){
            for(size_t j = 0; j < len; ++j)
              in[j] = hotSample(1);
            s->process(in, y, len);
            finite = finite && finiteSamples(y, len);
          }
          finite = finite && is_finite(s->readTap(v));
          CHECK(finite);
          if(!finite)
            debugMessage("extreme setter: which, value", (float)which, v);
          KarplusStrongString::destroy(s);
        }
      }
    }
    {
      TEST("KarplusStrongStringBank: hot input at extreme settings, finite and bounded");
      const size_t len = 64, n = 2 * (size_t)SR;
      float in[len], y[len];
      KarplusStrongStringBank* bank = KarplusStrongStringBank::create(SR, 4, 20, 64);
      const float freqs[] = {20, 440, 3000, SR / 4};
      for(size_t k = 0; k < 4; ++k){
        KarplusStrongString* s = bank->getString(k);
        s->setFrequency(freqs[k]);
        s->setDecay(0);
        s->setBrightness(1);
        s->setPickPosition(0.5f);
      }
      bool ok = true;
      for(size_t i = 0; i < n; i += len){
        for(size_t j = 0; j < len; ++j)
          in[j] = hotSample(1e6f);
        bank->process(in, y, len);
        // four strings, each under 1e13 as above
        ok = ok && bounded(y, len, 4e13f);
      }
      CHECK(ok);
      // the coupling and the output gain at extreme finite values, strings of a 1 s T60, full-scale noise
      for(int which = 0; which < 2; ++which){
        for(float v : {1e30f, -1e30f, 0.0f, 1e-30f}){
          for(size_t k = 0; k < 4; ++k)
            bank->getString(k)->setDecay(1);
          bank->setCoupling(which == 0 ? v : 1);
          bank->setOutputGain(which == 1 ? v : 1);
          bank->reset();
          bool finite = true;
          for(size_t i = 0; i < SR / 4; i += len){
            for(size_t j = 0; j < len; ++j)
              in[j] = hotSample(1);
            bank->process(in, y, len);
            finite = finite && finiteSamples(y, len);
          }
          CHECK(finite);
          if(!finite)
            debugMessage("bank extreme: which, value", (float)which, v);
        }
      }
      KarplusStrongStringBank::destroy(bank);
    }
    {
      // last: a regression here hangs
      TEST("KarplusStrongStringBank: a maxBlock of 0 is taken as 1");
      KarplusStrongStringBank* bank = KarplusStrongStringBank::create(SR, 2, 20, 0);
      bank->getString(0)->setFrequency(220);
      bank->getString(0)->pluck(1);
      float y[64];
      bank->process(nullptr, y, 64);
      CHECK(bounded(y, 64));
      CHECK(peakOf(y, 64) > 0.01f);
      KarplusStrongStringBank::destroy(bank);
    }
  }
};
