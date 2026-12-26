#include "TestPatch.hpp"
#include "AdaaWaveshaper.h"

/*
 * Unit test for AdaaWaveshaper.h: each curve's antiderivative against its closed
 * form (log cosh, the clip's quadratic, the LUT's exact piecewise
 * integral); the ADAA mean against a double-precision mean over random
 * segments of every length; the ill-conditioned case near x[n] = x[n-1]
 * (exact at a zero step, TANH's fallback continuous across EPSILON, short
 * steps across a knee exact for HARD_CLIP and LUT); DC and a slow ramp giving the
 * static curve; the plain mode and the block call against the per-sample
 * one; bounds; and ADAA lowering the aliasing of a driven 4.99 kHz sine.
 */
class AdaaWaveshaperTestPatch : public TestPatch {
public:
  static constexpr float RANGE = 4.0f;
  static constexpr int POINTS = 129;
#ifdef __FAST_MATH__
  // TANH's error bounds: reassociation undoes meanTanh's grouping against cancellation, about ten times the error
  static constexpr float TANH_LOSS = 10;
#else
  static constexpr float TANH_LOSS = 1;
#endif

  // an asymmetric soft clip: tanh above zero, a harder, lower one below
  static float asym(float x){
    return x >= 0.0f ? tanhf(x) : 0.5f * tanhf(2.0f * x);
  }

  // the exact integral from -RANGE to x of the table's linear interpolation
  static double lutIntegral(const float* t, double x){
    double h = 2.0 * RANGE / (POINTS - 1);
    if(x <= -RANGE)
      return t[0] * (x + RANGE);
    double s = 0;
    int k = 0;
    for(; k < POINTS - 1 && -RANGE + (k + 1) * h <= x; ++k)
      s += 0.5 * h * ((double)t[k] + t[k + 1]);
    if(k == POINTS - 1)
      return s + t[POINTS - 1] * (x - RANGE);
    double u = (x - (-RANGE + k * h)) / h;
    return s + h * (u * t[k] + 0.5 * u * u * ((double)t[k + 1] - t[k]));
  }

  static double lutValue(const float* t, double x){
    double h = 2.0 * RANGE / (POINTS - 1);
    if(x <= -RANGE)
      return t[0];
    if(x >= RANGE)
      return t[POINTS - 1];
    double u = (x + RANGE) / h;
    int k = std::min((int)u, POINTS - 2);
    return t[k] + (u - k) * ((double)t[k + 1] - t[k]);
  }

  static double logCosh(double x){
    double u = fabs(x);
    return u + log1p(exp(-2 * u)) - log(2.0);
  }

  static double clipIntegral(double x){
    double u = fabs(x);
    return u <= 1 ? 0.5 * x * x : u - 0.5;
  }

  // the exact mean of curve c over [b, a], in double
  static double exactMean(AdaaWaveshaper::Curve c, const float* t, float a, float b){
    double da = a, db = b, d = da - db;
    if(fabs(d) < 1e-9){
      double m = 0.5 * (da + db);
      return c == AdaaWaveshaper::TANH ? tanh(m) : c == AdaaWaveshaper::HARD_CLIP ? std::max<double>(-1, std::min<double>(1, m))
        : lutValue(t, m);
    }
    if(c == AdaaWaveshaper::TANH)
      return (logCosh(da) - logCosh(db)) / d;
    if(c == AdaaWaveshaper::HARD_CLIP)
      return (clipIntegral(da) - clipIntegral(db)) / d;
    return (lutIntegral(t, da) - lutIntegral(t, db)) / d;
  }

  struct Lcg {
    uint32_t s = 12345;
    float next(){ // [0, 1)
      s = s * 1664525u + 1013904223u;
      return (s >> 8) * (1.0f / 16777216.0f);
    }
  };

  // aliased energy over harmonic energy (dB) of f0 = 499 * 48000 / 4800, at amp
  static double aliasDb(AdaaWaveshaper& g, float amp){
    const int N = 4800, CYCLES = 499;
    g.reset();
    for(int n = 0; n < N; ++n)
      g.process(amp * (float)sin(2 * M_PI * CYCLES * n / (double)N));
    static float y[N];
    for(int n = 0; n < N; ++n)
      y[n] = g.process(amp * (float)sin(2 * M_PI * CYCLES * n / (double)N));
    double total = 0, mean = 0;
    for(int n = 0; n < N; ++n)
      mean += y[n];
    mean /= N;
    for(int n = 0; n < N; ++n)
      total += (y[n] - mean) * (y[n] - mean);
    double harmonic = 0;
    for(int m = 1; CYCLES * m < N / 2; ++m){
      double re = 0, im = 0;
      for(int n = 0; n < N; ++n){
        double ph = 2 * M_PI * (double)((long)CYCLES * m * n % N) / N;
        re += y[n] * cos(ph);
        im += y[n] * sin(ph);
      }
      harmonic += 2 * (re * re + im * im) / N;
    }
    return 10 * log10(std::max<double>(total - harmonic, 1e-30) / harmonic);
  }

  AdaaWaveshaperTestPatch(){
    float table[POINTS];
    for(int i = 0; i < POINTS; ++i)
      table[i] = asym(-RANGE + i * (2 * RANGE / (POINTS - 1)));
    AdaaWaveshaper tanhShaper(AdaaWaveshaper::TANH), clipShaper(AdaaWaveshaper::HARD_CLIP);
    AdaaWaveshaper* lut = AdaaWaveshaper::create(table, POINTS, RANGE);
    AdaaWaveshaper* lutFn = AdaaWaveshaper::create(asym, POINTS, RANGE);
    AdaaWaveshaper* shapers[3] = {&tanhShaper, &clipShaper, lut};
    {
      TEST("curves");
      CHECK_EQUAL(tanhShaper.getCurve(), AdaaWaveshaper::TANH);
      CHECK_EQUAL(clipShaper.getCurve(), AdaaWaveshaper::HARD_CLIP);
      CHECK_EQUAL(lut->getCurve(), AdaaWaveshaper::LUT);
      CHECK_EQUAL(AdaaWaveshaper(AdaaWaveshaper::LUT).getCurve(), AdaaWaveshaper::TANH);
      for(float x = -6; x <= 6; x += 0.01f){
        CHECK_CLOSE(tanhShaper.shape(x), tanhf(x), 1e-7f);
        CHECK_EQUAL(clipShaper.shape(x), std::max(-1.0f, std::min(1.0f, x)));
        CHECK_CLOSE(lut->shape(x), (float)lutValue(table, x), 1e-6f);
        CHECK_EQUAL(lut->shape(x), lutFn->shape(x));
        // within the range the table holds the curve to its interpolation
        // error, h^2 |f''| / 8 (|f''| <= 1.54 below zero)
        if(fabsf(x) <= RANGE)
          CHECK_CLOSE(lut->shape(x), asym(x), 8e-4f);
      }
      // the points themselves, and the held ends
      for(int i = 0; i < POINTS; ++i)
        CHECK_CLOSE(lut->shape(-RANGE + i * (2 * RANGE / (POINTS - 1))), table[i], 1e-6f);
      CHECK_EQUAL(lut->shape(-100.0f), table[0]);
      CHECK_EQUAL(lut->shape(100.0f), table[POINTS - 1]);
    }
    {
      TEST("known antiderivatives");
      float worst[3] = {0, 0, 0};
      for(float x = -20; x <= 20; x += 0.037f){
        worst[0] = std::max(worst[0], fabsf(tanhShaper.antiderivative(x) - (float)logCosh(x)));
        worst[1] = std::max(worst[1], fabsf(clipShaper.antiderivative(x) - (float)clipIntegral(x)));
        worst[2] = std::max(worst[2], fabsf(lut->antiderivative(x) - (float)lutIntegral(table, x)));
      }
      debugMessage("antiderivative error tanh/clip/lut", worst[0], worst[1], worst[2]);
      // float rounding of values up to 20
      CHECK(worst[0] < 4e-6f);
      CHECK(worst[1] < 4e-6f);
      CHECK(worst[2] < 4e-6f);
      CHECK_EQUAL(tanhShaper.antiderivative(0.0f), 0.0f);
      CHECK_EQUAL(lut->antiderivative(-RANGE), 0.0f);
      // log cosh does not overflow
      CHECK_CLOSE(tanhShaper.antiderivative(100.0f), 100.0f - (float)M_LN2, 1e-5f);
      // the LUT of tanh integrates to log cosh, to the table's error
      AdaaWaveshaper* t = AdaaWaveshaper::create(tanhf, POINTS, RANGE);
      float w = 0;
      for(float x = -RANGE; x <= RANGE; x += 0.01f)
        w = std::max(w, fabsf((t->antiderivative(x) - t->antiderivative(0)) - (float)logCosh(x)));
      debugMessage("LUT of tanh against log cosh", w);
      // the interpolation error integrated: about h^2 |f''| / 12 a unit
      CHECK(w < 5e-4f);
      AdaaWaveshaper::destroy(t);
      // a three-point hard clip table is the HARD_CLIP curve, mean and all
      const float clipTable[5] = {-1, -1, 0, 1, 1};
      AdaaWaveshaper* c = AdaaWaveshaper::create(clipTable, 5, 2.0f);
      Lcg r;
      float wm = 0;
      for(int i = 0; i < 20000; ++i){
        float a = 8 * r.next() - 4, b = a + (r.next() - 0.5f) * (i & 1 ? 0.01f : 4.0f);
        wm = std::max(wm, fabsf(c->mean(a, b) - clipShaper.mean(a, b)));
      }
      debugMessage("clip table against HARD_CLIP", wm);
      CHECK(wm < 2e-6f);
      AdaaWaveshaper::destroy(c);
    }
    {
      TEST("mean against the exact integral");
      Lcg r;
      for(int s = 0; s < 3; ++s){
        float worst = 0;
        for(int i = 0; i < 200000; ++i){
          // centres over +-6, steps from 1e-7 to 10, both signs
          float a = 12 * r.next() - 6;
          float d = powf(10.0f, -7 + 8 * r.next()) * (r.next() < 0.5f ? -1 : 1);
          float b = a - d;
          float e = fabsf(shapers[s]->mean(a, b) - (float)exactMean(shapers[s]->getCurve(), table, a, b));
          worst = std::max(worst, e);
        }
        debugMessage("mean error", (float)s, worst);
        CHECK(worst < (s == 0 ? 1e-4f * TANH_LOSS : 4e-6f));
      }
    }
    {
      TEST("fallback near x[n] = x[n-1]");
      const float xs[] = {-5.0f, -1.0f, -0.3f, 0.0f, 0.5f, 1.0f, 2.5f};
      for(int s = 0; s < 3; ++s){
        AdaaWaveshaper& g = *shapers[s];
        for(float x : xs){
          // a zero step is the curve itself, exactly
          CHECK_EQUAL(g.mean(x, x), g.shape(x));
          // steps either side of EPSILON agree with the exact mean, so the
          // switch is continuous
          const float steps[] = {1e-7f, 1e-5f, 0.99f * AdaaWaveshaper::EPSILON, 1.01f * AdaaWaveshaper::EPSILON, 3e-3f};
          for(float d : steps){
            float a = x + d;
            float m = g.mean(a, x);
            CHECK(finiteSample(m));
            CHECK_CLOSE(m, (float)exactMean(g.getCurve(), table, a, x), s == 0 ? 8e-5f * TANH_LOSS : 2e-6f);
            // symmetric, exactly; TANH under -ffast-math, where each order's cancelling differences round their
            // own way, to its error bound (GCC for a Cortex-M: 2.9e-4)
            float swapped = g.mean(x, a);
            CHECK(swapped == m || (s == 0 && fastMathClose(swapped, m, 8e-5f * TANH_LOSS)));
          }
          float below = g.mean(x + 0.999f * AdaaWaveshaper::EPSILON, x);
          float above = g.mean(x + 1.001f * AdaaWaveshaper::EPSILON, x);
          CHECK_CLOSE(below, above, s == 0 ? 1e-4f * TANH_LOSS : 4e-6f);
        }
      }
      // short steps across a knee of the clip and a point of the table,
      // where a midpoint would be off by the change of slope times step / 8
      const float steps[] = {1e-6f, 1e-4f, 0.5f * AdaaWaveshaper::EPSILON, 2 * AdaaWaveshaper::EPSILON};
      const float knee = -RANGE + 70 * (2 * RANGE / (POINTS - 1));
      for(float d : steps){
        for(float k : {1.0f, -1.0f}){
          float a = k + 0.3f * d, b = k - 0.7f * d;
          CHECK_CLOSE(clipShaper.mean(a, b), (float)exactMean(AdaaWaveshaper::HARD_CLIP, table, a, b), 1e-6f);
        }
        float a = knee + 0.3f * d, b = knee - 0.7f * d;
        CHECK_CLOSE(lut->mean(a, b), (float)exactMean(AdaaWaveshaper::LUT, table, a, b), 1e-6f);
      }
    }
    {
      TEST("DC gives the static curve");
      const float levels[] = {-3.0f, -0.5f, 0.0f, 0.7f, 2.5f};
      for(int s = 0; s < 3; ++s){
        for(float c : levels){
          shapers[s]->reset();
          shapers[s]->process(c);
          bool exact = true;
          for(int n = 0; n < 100; ++n)
            exact = exact && shapers[s]->process(c) == shapers[s]->shape(c);
          CHECK(exact);
        }
      }
    }
    {
      TEST("slow ramp follows the static curve");
      // under and over EPSILON per sample: the output is the curve at the
      // half-sample-delayed input
      const float slopes[] = {1e-4f, 4e-3f};
      for(int s = 0; s < 3; ++s){
        for(float k : slopes){
          AdaaWaveshaper& g = *shapers[s];
          g.reset();
          g.process(-3.0f);
          float worstMid = 0, worstNow = 0;
          for(int n = 1; -3.0f + n * k <= 3.0f; ++n){
            float x = -3.0f + n * k, xp = -3.0f + (n - 1) * k;
            float y = g.process(x);
            worstMid = std::max(worstMid, fabsf(y - g.shape(0.5f * (x + xp))));
            worstNow = std::max(worstNow, fabsf(y - g.shape(x)));
          }
          debugMessage("ramp error mid/now", k, worstMid, worstNow);
          // within |f''| k^2 / 24 plus rounding for TANH, exact within a
          // piece for HARD_CLIP and LUT, and across a table point off by
          // the change of slope (h |f''| <= 0.1) times k / 8; and half a
          // step of slope at most 1 (the asymmetric curve's is 1 at zero)
          CHECK(worstMid < (s == 0 ? 5e-5f * TANH_LOSS : s == 1 ? 2e-6f : 0.1f * k / 8 + 2e-6f));
          CHECK(worstNow <= 0.5f * k * 1.001f + 5e-5f);
        }
      }
    }
    {
      TEST("plain mode, block call and reset");
      Lcg r;
      float in[257], out[257];
      for(int i = 0; i < 257; ++i)
        in[i] = (r.next() - 0.5f) * (i < 128 ? 0.002f : 12.0f) + (i < 128 ? 0.3f : 0.0f);
      for(int s = 0; s < 3; ++s){
        AdaaWaveshaper& g = *shapers[s];
        for(int on = 0; on < 2; ++on){
          g.setAntialiasing(on);
          CHECK_EQUAL(g.getAntialiasing(), (bool)on);
          g.reset();
          g.process(in, out, 100);
          g.process(in + 100, out + 100, 157);
          g.reset();
          bool same = true;
          for(int i = 0; i < 257; ++i){
            float y = g.process(in[i]);
            // TANH's block loop and meanTanh: fast-math reassociates each its own way (TANH_LOSS)
            same = same && (y == out[i] || (s == 0 && fastMathClose(y, out[i], 1e-4f)));
          }
          CHECK(same);
          if(!on){
            // TANH's block loop under -ffast-math: rounded its own way, by an ulp
            bool plain = true;
            for(int i = 0; i < 257; ++i)
              plain = plain && (out[i] == g.shape(in[i]) || (s == 0 && fastMathClose(out[i], g.shape(in[i]), 2e-7f)));
            CHECK(plain);
          }
        }
        g.setAntialiasing(true);
        g.process(5.0f);
        g.reset();
        CHECK_EQUAL(g.process(0.0f), g.shape(0.0f));
      }
    }
    {
      TEST("bounded");
      Lcg r;
      for(int s = 0; s < 3; ++s){
        AdaaWaveshaper& g = *shapers[s];
        g.reset();
        float peak = 0;
        bool finite = true;
        for(int n = 0; n < 48000; ++n){
          float y = g.process((r.next() - 0.5f) * (n & 1 ? 200.0f : 2.0f));
          peak = std::max(peak, fabsf(y));
          finite = finite && finiteSample(y);
        }
        CHECK(finite);
        CHECK(peak <= 1.0f + 1e-5f);
      }
      // a Nyquist square through the clip averages to nothing
      clipShaper.reset();
      clipShaper.process(10.0f);
      CHECK_EQUAL(clipShaper.process(-10.0f), 0.0f);
    }
    {
      TEST("ADAA lowers aliasing");
      for(int s = 0; s < 3; ++s){
        AdaaWaveshaper& g = *shapers[s];
        g.setAntialiasing(true);
        double on = aliasDb(g, 3.0f);
        g.setAntialiasing(false);
        double off = aliasDb(g, 3.0f);
        g.setAntialiasing(true);
        debugMessage("alias dB adaa/plain", (float)s, (float)on, (float)off);
        CHECK(on < off - 4);
      }
    }
    {
      TEST("LUT edge cases: a NaN input stays in the table, a short table, a bad range");
      const float one[] = {0.3f};
      AdaaWaveshaper* a = AdaaWaveshaper::create(one, 1, 1.0f);
      CHECK_CLOSE(a->shape(1.0f), 0.3f, 1e-6f);
      CHECK_CLOSE(a->shape(-1.0f), 0.3f, 1e-6f);
      const float ramp[] = {-1.0f, 0.0f, 1.0f};
      AdaaWaveshaper* b = AdaaWaveshaper::create(ramp, 3, -2.0f);
      CHECK_CLOSE(b->shape(0.5f), 0.5f, 1e-6f); // range 1
      // NaN is the caller's error, and may give NaN, but must not index outside the table (the sanitizers check)
      bool finite = true;
      const float nan = notANumber();
      for(AdaaWaveshaper* g : {a, b, lut}){
        g->reset();
        g->process(nan);
        g->process(0.0f);
        g->shape(nan);
        for(float x = -5.0f; x <= 5.0f; x += 0.25f){
          g->mean(nan, x);
          g->mean(x, nan);
        }
        float in[4] = {0.5f, nan, 0.25f, 0.5f}, out[4];
        g->process(in, out, 4);
        g->reset();
        for(int n = 0; n < 4; ++n)
          finite = finite && finiteSample(g->process(0.25f * n));
      }
      CHECK(finite);
      AdaaWaveshaper::destroy(a);
      AdaaWaveshaper::destroy(b);
    }
    {
      TEST("AdaaWaveshaper: hot input at extreme settings, finite and bounded");
      // input up to +-1e6: the mean of the curve over a segment is within the curve's range, +-1 here, the table's
      // for LUT (with float rounding)
      const float steps[] = {-0.5f, 0.25f, 1.0f, -1.0f};
      AdaaWaveshaper* tables[] = {AdaaWaveshaper::create(steps, 4, 1e30f), AdaaWaveshaper::create(steps, 4, 1e-30f),
                                  AdaaWaveshaper::create(steps, 4, 0.0f), AdaaWaveshaper::create(steps, 4, -1e30f),
                                  AdaaWaveshaper::create(tanhf, 4, 1e30f), AdaaWaveshaper::create(steps, 4, FLT_MAX)};
      AdaaWaveshaper* all[] = {&tanhShaper, &clipShaper, lut, lutFn, tables[0], tables[1], tables[2], tables[3],
                               tables[4], tables[5]};
      float in[64], out[64];
      for(AdaaWaveshaper* g : all){
        for(int on = 0; on < 2; ++on){
          g->setAntialiasing(on);
          g->reset();
          bool bounded = true;
          for(int b = 0; b < 48000 / 4 / 64; ++b){
            for(int i = 0; i < 64; ++i)
              in[i] = (b & 8) ? (i & 1 ? 1e6f : -1e6f) : hotSample(b & 4 ? 1e6f : 1e3f);
            if(b & 1){
              g->process(in, out, 64);
            }else{
              for(int i = 0; i < 64; ++i)
                out[i] = g->process(in[i]);
            }
            bounded = bounded && boundedSamples(out, 64, 1.0f + 1e-5f);
          }
          CHECK(bounded);
        }
        g->setAntialiasing(true);
      }
      for(AdaaWaveshaper* t : tables)
        AdaaWaveshaper::destroy(t);
    }
    AdaaWaveshaper::destroy(lut);
    AdaaWaveshaper::destroy(lutFn);
  }
};
