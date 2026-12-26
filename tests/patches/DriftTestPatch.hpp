#include "TestPatch.hpp"
#include "Drift.h"
#include "SineOscillator.h"

/*
 * Unit test for Drift: Drift off is exactly a ratio of 1, seeds repeat and
 * differ whatever the block size, and the walks stay in their bounds with the
 * spread and rate they are set to.
 */
class DriftTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;
  static constexpr int BLOCK = 64;

  static double cents(float ratio){
    return 1200.0 * log2((double)ratio);
  }

  // Walk statistics of one ratio stream, read once per walk step: peak and
  // RMS in cents, and the lag (s) where the autocorrelation falls to 1/e.
  struct Stats {
    double peak, rms, tau;
  };
  static Stats stats(const float* r, size_t n){
    double* c = new double[n];
    double mean = 0;
    for(size_t i = 0; i < n; ++i){
      c[i] = cents(r[i]);
      mean += c[i];
    }
    mean /= n;
    Stats s = {0, 0, 0};
    double var = 0;
    for(size_t i = 0; i < n; ++i){
      s.peak = max(s.peak, fabs(c[i]));
      var += (c[i] - mean) * (c[i] - mean);
    }
    s.rms = sqrt(var / n);
    double prev = 1;
    for(size_t lag = 1; lag < n / 4; ++lag){
      double acc = 0;
      for(size_t i = 0; i + lag < n; ++i)
        acc += (c[i] - mean) * (c[i + lag] - mean);
      double rho = acc / var * n / (n - lag);
      if(rho <= exp(-1.0)){
        double frac = (prev - exp(-1.0)) / (prev - rho);
        s.tau = (lag - 1 + frac) * Drift::CONTROL / SR;
        break;
      }
      prev = rho;
    }
    delete[] c;
    return s;
  }

  static double correlation(const float* a, const float* b, size_t n){
    double sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
    for(size_t i = 0; i < n; ++i){
      double x = cents(a[i]), y = cents(b[i]);
      sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y;
    }
    double cov = sab - sa * sb / n;
    return cov / sqrt((saa - sa * sa / n) * (sbb - sb * sb / n));
  }

  DriftTestPatch(){
    testOff();
    testSeeds();
    testWalk();
    testRamp();
    testHot();
  }

  void testOff(){
    TEST("Drift off is exact");
    Drift* d = Drift::create(SR, 5);
    d->setRate(3);
    SineOscillator* a = SineOscillator::create(SR);
    SineOscillator* b = SineOscillator::create(SR);
    FloatArray p = FloatArray::create(BLOCK);
    FloatArray c = FloatArray::create(BLOCK);
    FloatArray fa = FloatArray::create(BLOCK);
    FloatArray fb = FloatArray::create(BLOCK);
    bool unit = true, same = true;
    for(int i = 0; i < 10 * SR / BLOCK; ++i){
      d->generate(p, c);
      for(int k = 0; k < BLOCK; ++k){
        unit = unit && p[k] == 1.0f && c[k] == 1.0f;
        a->setFrequency(440.0f * p[k]);
        fa[k] = a->generate();
        b->setFrequency(440.0f);
        fb[k] = b->generate();
        same = same && fa[k] == fb[k];
      }
    }
    CHECK(unit);
    CHECK(same);
    CHECK_EQUAL(d->getPitchRatio(), 1.0f);
    CHECK_EQUAL(d->getCutoffRatio(), 1.0f);
    // and back to exact after drifting
    d->setDetune(30);
    d->advance(SR);
    CHECK(d->getPitchRatio() != 1.0f);
    d->setDetune(0);
    d->advance(2 * Drift::CONTROL);
    CHECK_EQUAL(d->getPitchRatio(), 1.0f);
    Drift::destroy(d);
    SineOscillator::destroy(a);
    SineOscillator::destroy(b);
    FloatArray::destroy(p);
    FloatArray::destroy(c);
    FloatArray::destroy(fa);
    FloatArray::destroy(fb);
  }

  void testSeeds(){
    TEST("Drift seeds repeat and differ, whatever the block size");
    const int n = 4 * SR;
    Drift* a = Drift::create(SR, 11);
    Drift* b = Drift::create(SR, 11);
    Drift* c = Drift::create(SR, 12);
    Drift* d = Drift::create(SR, 11);
    Drift* e = Drift::create(SR, 11);
    Drift* all[] = {a, b, c, d, e};
    for(Drift* x : all){
      x->setRate(2);
      x->setDetune(15);
      x->setCutoffSlop(100);
    }
    float* pa = new float[n];
    float* ca = new float[n];
    float* pb = new float[n];
    float* cb = new float[n];
    float* pc = new float[n];
    float* pd = new float[n];
    for(int i = 0; i < n; i += BLOCK)
      a->generate(FloatArray(pa + i, BLOCK), FloatArray(ca + i, BLOCK));
    // odd block sizes, pitch only, then pitch and cutoff
    int i = 0, len = 1;
    while(i < n){
      int m = min(len, n - i);
      if(len % 2)
        b->generate(FloatArray(pb + i, m));
      else
        b->generate(FloatArray(pb + i, m), FloatArray(cb + i, m));
      i += m;
      len = len % 97 + 13;
    }
    for(int i = 0; i < n; i += BLOCK)
      c->generate(FloatArray(pc + i, BLOCK));
    // one ratio per block
    bool perBlock = true;
    for(int i = 0; i < n; i += 48){
      pd[i] = d->getPitchRatio();
      perBlock = perBlock && pd[i] == pa[i] && d->getCutoffRatio() == ca[i];
      d->advance(48);
    }
    bool same = true, differs = false;
    for(int i = 0; i < n; ++i){
      same = same && pa[i] == pb[i];
      differs = differs || pa[i] != pc[i];
    }
    CHECK(same);
    CHECK(differs);
    CHECK(perBlock);
    CHECK(pa[2 * Drift::CONTROL] != pc[2 * Drift::CONTROL]); // voices differ from the first steps
    e->advance(1001);
    e->setSeed(11); // restarts at seed 11's start
    bool reseeded = true;
    // a started at a ratio of 1, before its setDetune(); from the second step on they agree
    for(int i = 0; i < n; ++i){
      reseeded = reseeded && (i < 2 * Drift::CONTROL || e->getPitchRatio() == pa[i]);
      e->advance(1);
    }
    CHECK(reseeded);
    for(Drift* x : all)
      Drift::destroy(x);
    delete[] pa;
    delete[] ca;
    delete[] pb;
    delete[] cb;
    delete[] pc;
    delete[] pd;
  }

  void testWalk(){
    TEST("Drift walks: bound, spread, rate, independence");
    const float rates[] = {0.5f, 4.0f};
    for(float rate : rates){
      const size_t steps = (size_t)(400 * SR / Drift::CONTROL);
      Drift* a = Drift::create(SR, 21);
      Drift* b = Drift::create(SR, 22);
      a->setRate(rate);
      b->setRate(rate);
      a->setDetune(20);
      b->setDetune(20);
      a->setCutoffSlop(400);
      b->setCutoffSlop(400);
      float* pa = new float[steps];
      float* ca = new float[steps];
      float* pb = new float[steps];
      for(size_t i = 0; i < steps; ++i){
        pa[i] = a->getPitchRatio();
        ca[i] = a->getCutoffRatio();
        pb[i] = b->getPitchRatio();
        a->advance(Drift::CONTROL);
        b->advance(Drift::CONTROL);
      }
      Stats p = stats(pa, steps);
      Stats c = stats(ca, steps);
      CHECK(p.peak <= 20.001);
      CHECK(p.peak >= 18);
      CHECK(c.peak <= 400.01);
      CHECK(c.peak >= 360);
      CHECK(fabs(p.rms / (Drift::SIGMA * 20) - 1) < 0.1);
      CHECK(fabs(c.rms / (Drift::SIGMA * 400) - 1) < 0.1);
      double fc = 1 / (2 * M_PI * p.tau);
      CHECK(fabs(fc / rate - 1) < 0.15);
      if(fabs(fc / rate - 1) >= 0.15)
        debugMessage("rate, measured", rate, (float)fc);
      CHECK(fabs(1 / (2 * M_PI * c.tau) / rate - 1) < 0.15);
      CHECK(fabs(correlation(pa, ca, steps)) < 0.1);
      CHECK(fabs(correlation(pa, pb, steps)) < 0.1);
      Drift::destroy(a);
      Drift::destroy(b);
      delete[] pa;
      delete[] ca;
      delete[] pb;
    }
    {
      Drift d(SR, 3);
      d.setDetune(10000);
      CHECK_EQUAL(d.getDetune(), Drift::MAX_CENTS);
      d.setRate(1000);
      CHECK_EQUAL(d.getRate(), Drift::MAX_RATE);
      d.setRate(0);
      d.setDetune(50);
      d.advance(2 * Drift::CONTROL);
      float held = d.getPitchRatio();
      d.advance(SR);
      CHECK_EQUAL(d.getPitchRatio(), held); // rate 0 holds the walk
      // the ratio polynomial at the bound
      d.setDetune(Drift::MAX_CENTS);
      d.setSeed(3);
      d.setRate(50);
      double worst = 0;
      for(int i = 0; i < 2000; ++i){
        d.advance(Drift::CONTROL);
        worst = max(worst, fabs(cents(d.getPitchRatio())));
      }
      CHECK(worst <= Drift::MAX_CENTS + 0.01);
    }
  }

  void testRamp(){
    TEST("Drift ratios ramp between walk steps");
    Drift d(SR, 9);
    d.setRate(MAX_RATE_TEST);
    d.setDetune(100);
    FloatArray p = FloatArray::create(SR);
    d.generate(p);
    // a step is at most SIGMA sqrt(3) of the bound, over CONTROL samples
    double worst = 0;
    for(size_t i = 1; i < p.getSize(); ++i)
      worst = max(worst, fabs(cents(p[i]) - cents(p[i - 1])));
    CHECK(worst <= 2 * 100 * Drift::SIGMA * 1.7321 / Drift::CONTROL + 0.01);
    CHECK(worst > 0);
    FloatArray::destroy(p);
  }
  void testHot(){
    TEST("Drift: hot input at extreme settings, finite and bounded");
    // rates, detunes and slops of +-1e30, 0 and 1e-30 (clamped to their ranges): the ratios stay within
    // MAX_CENTS, 2^(+-1/2), to the 5th-order exp's rounding
    const float E[] = {1e30f, -1e30f, 0, 1e-30f, Drift::MAX_RATE, Drift::MAX_CENTS};
    Drift* d = Drift::create(SR, 7);
    FloatArray p = FloatArray::create(BLOCK);
    FloatArray c = FloatArray::create(BLOCK);
    bool ok = true;
    for(int e = 0; e < 36; ++e){
      d->setRate(E[e % 6]);
      d->setDetune(E[(e / 6) % 6]);
      d->setCutoffSlop(E[(e + 3) % 6]);
      for(int b = 0; b < 40; ++b){
        d->generate(p, c);
        for(int i = 0; i < BLOCK; ++i){
          ok = ok && fabs_below(p[i] - 1.0f, 0.4143f) && fabs_below(c[i] - 1.0f, 0.4143f);
          ok = ok && p[i] > 0.7071f && c[i] > 0.7071f;
        }
      }
    }
    // 3 s at the fastest walk and the widest bounds
    d->setRate(Drift::MAX_RATE);
    d->setDetune(Drift::MAX_CENTS);
    d->setCutoffSlop(Drift::MAX_CENTS);
    for(int b = 0; b < 3 * SR / BLOCK; ++b){
      d->generate(p, c);
      for(int i = 0; i < BLOCK; ++i)
        ok = ok && p[i] > 0.7071f && p[i] < 1.4143f && c[i] > 0.7071f && c[i] < 1.4143f;
    }
    CHECK(ok);
    FloatArray::destroy(p);
    FloatArray::destroy(c);
    Drift::destroy(d);
  }
  static constexpr float MAX_RATE_TEST = Drift::MAX_RATE;
};
