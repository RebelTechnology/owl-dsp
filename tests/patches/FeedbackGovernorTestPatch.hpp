#include "TestPatch.hpp"
#include "FeedbackGovernor.h"
#include "DelayLine.h"
#include "Mixer.h"
#include "RandomLFO.h"

/*
 * Unit test for FeedbackGovernor.h: the clipper's curve is linear to the threshold,
 * continuous with a continuous slope, monotone and odd, and holds at the
 * ceiling; below the threshold the output is the input, bit for bit, with
 * and without ADAA and limiter; ADAA gives the mean of the excess over each
 * step, crossfaded to plain ADAA while clipping (against a double-precision
 * integral), a Nyquist square dies out, the output stays within
 * BOUND times the ceiling (the ceiling without ADAA), and ADAA lowers the aliasing of a driven 4.99 kHz sine. A
 * four-line Hadamard loop with a gain of 2 behind a FeedbackGovernor per line stays
 * bounded; with the limiter at 0.4 it settles there, under the threshold.
 */
class FeedbackGovernorTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;

  // the exact mean of g = x - f(x) over [b, a], by Simpson's rule in double
  static double meanExcess(const FeedbackGovernor& g, double a, double b){
    if(a == b)
      return a - g.clip((float)a);
    const int K = 2000;
    double h = (a - b) / K, sum = 0;
    for(int k = 0; k <= K; ++k){
      double x = b + k * h;
      double e = x - g.clip((float)x);
      sum += (k == 0 || k == K ? 1 : k & 1 ? 4 : 2) * e;
    }
    return sum * h / 3 / (a - b);
  }

  // aliased energy over harmonic energy (dB) of f0 = 499 * SR / 4800, at amp
  static double aliasDb(FeedbackGovernor& g, float amp){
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

  // four lines, Hadamard feedback with gain k behind one FeedbackGovernor per line;
  // 0.2 s of noise, then silence; returns the peak over the last second, and
  // the peak over all
  static void loop(float k, float limiterLevel, float seconds, float& lastPeak, float& peak,
                   bool& finite){
    const int N = 4;
    const int delays[N] = {1031, 1327, 1523, 1871};
    DelayLine<NO_INTERPOLATION>* lines[N];
    FeedbackGovernor* gov[N];
    for(int i = 0; i < N; ++i){
      lines[i] = DelayLine<NO_INTERPOLATION>::create(2048);
      gov[i] = FeedbackGovernor::create(SR);
      if(limiterLevel > 0)
        gov[i]->setLimiter(limiterLevel);
    }
    RandomSource rng(7);
    long len = (long)(seconds * SR);
    peak = lastPeak = 0;
    finite = true;
    for(long n = 0; n < len; ++n){
      float in = n < SR / 5 ? 0.5f * rng.nextBipolar() : 0.0f;
      float s[N];
      for(int i = 0; i < N; ++i)
        s[i] = lines[i]->read(DelayTime(delays[i], 0.0f));
      Mixer<N>::hadamard(s);
      for(int i = 0; i < N; ++i){
        float y = gov[i]->process(k * s[i] + in);
        lines[i]->write(y);
        finite = finite && is_finite(y);
        peak = max(peak, fabsf(y));
        if(n >= len - SR)
          lastPeak = max(lastPeak, fabsf(y));
      }
    }
    for(int i = 0; i < N; ++i){
      DelayLine<NO_INTERPOLATION>::destroy(lines[i]);
      FeedbackGovernor::destroy(gov[i]);
    }
  }

  FeedbackGovernorTestPatch(){
    {
      TEST("curve");
      FeedbackGovernor g(SR, 0.5f, 1.0f);
      float err = 0, slopeJump = 0, prev = 0;
      bool monotone = true, odd = true;
      for(int i = 0; i <= 4000; ++i){
        float x = i * 0.001f;
        float y = g.clip(x);
        if(x <= 0.5f)
          err = max(err, fabsf(y - x));
        monotone = monotone && y >= prev;
        odd = odd && g.clip(-x) == -y;
        prev = y;
      }
      CHECK_EQUAL(err, 0.0f);
      CHECK(monotone);
      CHECK(odd);
      CHECK_EQUAL(g.clip(2.0f), 1.0f);
      CHECK_EQUAL(g.clip(-100.0f), -1.0f);
      // slope 1 into the knee, 0 at its end (T + w = 1.5), continuous value
      const float h = 1e-3f;
      slopeJump = fabsf((g.clip(0.5f + h) - g.clip(0.5f)) / h - 1.0f);
      CHECK(slopeJump < 2e-3f);
      CHECK(fabsf((g.clip(1.5f) - g.clip(1.5f - h)) / h) < 2e-3f);
      CHECK_CLOSE(g.clip(1.0f), 1.0f - 0.25f / 2.0f, 1e-6f);
      // C = T: a hard clipper
      FeedbackGovernor hard(SR, 0.7f, 0.7f);
      CHECK_EQUAL(hard.clip(0.7f), 0.7f);
      CHECK_EQUAL(hard.clip(0.71f), 0.7f);
      CHECK_EQUAL(hard.clip(-3.0f), -0.7f);
      FeedbackGovernor low(SR, 0.7f, 0.2f);
      CHECK_EQUAL(low.getCeiling(), 0.7f);
    }
    {
      TEST("transparent below the threshold");
      FeedbackGovernor* g = FeedbackGovernor::create(SR, 0.5f, 1.0f);
      FeedbackGovernor plain(SR, 0.5f, 1.0f);
      plain.setAntialiasing(false);
      FeedbackGovernor limited(SR, 0.5f, 1.0f);
      limited.setLimiter(0.5f);
      RandomSource rng(3);
      bool same = true;
      for(int n = 0; n < 48000; ++n){
        float x = 0.5f * rng.nextBipolar();
        same = same && g->process(x) == x && plain.process(x) == x && limited.process(x) == x;
      }
      CHECK(same);
      CHECK_EQUAL(limited.getGain(), 1.0f);
      // and in blocks
      float buf[32], ref[32];
      for(int i = 0; i < 32; ++i)
        buf[i] = ref[i] = 0.49f * sinf(i * 0.3f);
      g->process(buf, buf, 32);
      bool block = true;
      for(int i = 0; i < 32; ++i)
        block = block && buf[i] == ref[i];
      CHECK(block);
      // after clipping, transparent again once the crossfade is back
      for(int n = 0; n < 100; ++n)
        g->process(n & 1 ? 1.2f : -0.9f);
      for(int n = 0; n < (int)(FeedbackGovernor::FADE_OUT * SR) + 2; ++n)
        g->process(0.3f * rng.nextBipolar());
      bool again = true;
      for(int n = 0; n < 1000; ++n){
        float x = 0.5f * rng.nextBipolar();
        again = again && g->process(x) == x;
      }
      CHECK(again);
      FeedbackGovernor::destroy(g);
    }
    {
      TEST("ADAA against an exact integral");
      // y = x - mean excess - (1 - b) (x - x1) / 2, b ramping down by
      // fadeIn while either sample is above T and up by fadeOut otherwise
      FeedbackGovernor g(SR, 0.5f, 1.0f);
      const double fadeIn = 1.0 / (FeedbackGovernor::FADE_IN * SR), fadeOut = 1.0 / (FeedbackGovernor::FADE_OUT * SR);
      RandomSource rng(11);
      double err = 0, b = 1;
      float x1 = 0;
      for(int t = 0; t < 8000; ++t){
        // steps of every size, within and across the pieces and signs, and
        // stretches below the threshold for the fade to return
        int k = (t / 500) % 2 ? 4 : t % 4;
        float scale = k == 0 ? 3.0f : k == 1 ? 1.6f : k == 2 ? 0.02f : k == 3 ? 1e-6f : 0.45f;
        float x = k == 2 || k == 3 ? x1 + scale * rng.nextBipolar() : scale * rng.nextBipolar();
        float y = g.process(x);
        b = fabsf(x) > 0.5f || fabsf(x1) > 0.5f ? std::max<double>(b - fadeIn, 0) : std::min<double>(b + fadeOut, 1);
        double expect = (double)x - meanExcess(g, x, x1) - (1 - b) * 0.5 * ((double)x - x1);
        expect = std::max<double>(-2, std::min<double>(2, expect));
        err = std::max(err, fabs(y - expect));
        x1 = x;
      }
      CHECK(err < 1e-5);
    }
    {
      TEST("bounded by the ceiling");
      FeedbackGovernor a(SR, 0.3f, 0.8f), b(SR, 0.3f, 0.8f), c(SR, 0.8f, 0.8f);
      b.setAntialiasing(false);
      RandomSource rng(5);
      float peak = 0;
      for(int n = 0; n < 48000; ++n){
        float x = (n & 1 ? 100.0f : 2.0f) * rng.nextBipolar();
        peak = max(peak, max(fabsf(a.process(x)), max(fabsf(b.process(x)), fabsf(c.process(x)))));
      }
      CHECK(peak <= FeedbackGovernor::BOUND * 0.8f);
      float plainPeak = 0;
      for(int n = 0; n < 48000; ++n)
        plainPeak = max(plainPeak, fabsf(b.process(100.0f * rng.nextBipolar())));
      CHECK(plainPeak <= 0.8f);
      // a Nyquist square: the excess average leaves it as it is, so the
      // crossfade to plain ADAA, whose mean is 0, removes it over FADE_IN
      FeedbackGovernor d(SR, 0.5f, 1.0f);
      float q = 0, last = 0;
      for(int n = 0; n < 100; ++n){
        last = fabsf(d.process(n & 1 ? 10.0f : -10.0f));
        q = max(q, last);
      }
      CHECK(q <= FeedbackGovernor::BOUND);
      CHECK_EQUAL(last, 0.0f);
    }
    {
      TEST("ADAA lowers aliasing");
      FeedbackGovernor a(SR, 0.5f, 1.0f), b(SR, 0.5f, 1.0f);
      b.setAntialiasing(false);
      double on = aliasDb(a, 2.0f), off = aliasDb(b, 2.0f);
      debugMessage("alias dB adaa/plain", (float)on, (float)off);
      CHECK(on < off - 6);
      // below the threshold there are no harmonics either way
      CHECK(aliasDb(a, 0.45f) < -90);
    }
    {
      TEST("loop gain 2 stays bounded");
      float last, peak;
      bool finite;
      loop(2.0f, 0, 4, last, peak, finite);
      CHECK(finite);
      CHECK(peak <= FeedbackGovernor::BOUND);
      // it runs away to the clipper and holds there
      CHECK(last > 0.5f);
    }
    {
      TEST("limiter holds a runaway loop below the threshold");
      float last, peak;
      bool finite;
      loop(2.0f, 0.4f, 6, last, peak, finite);
      CHECK(finite);
      CHECK(peak <= FeedbackGovernor::BOUND);
      debugMessage("limited loop last-second peak", last);
      CHECK(last > 0.3f);
      // level / envelope * x rounds to within an ulp of the level
      CHECK(last <= 0.4f * (1 + 1e-6f));
    }
    {
      TEST("reset");
      FeedbackGovernor g(SR);
      g.setLimiter(0.2f);
      for(int n = 0; n < 1000; ++n)
        g.process(0.9f);
      CHECK(g.getGain() < 0.5f);
      g.reset();
      CHECK_EQUAL(g.getGain(), 1.0f);
      CHECK_EQUAL(g.process(0.1f), 0.1f);
    }
    {
      TEST("FeedbackGovernor: hot input at extreme settings, finite and bounded");
      // input up to +-1e6: the output within BOUND times the ceiling with ADAA, the ceiling without
      RandomSource rng(19);
      float in[64], out[64];
      for(int on = 0; on < 2; ++on){
        for(float level : {0.0f, 0.3f}){
          for(float t : {0.0f, 0.5f, FeedbackGovernor::MAX_LEVEL}){
            FeedbackGovernor g(SR);
            g.setAntialiasing(on);
            g.setClipper(t, FeedbackGovernor::MAX_LEVEL);
            g.setLimiter(level, 0.01f, 0.2f);
            // the longest run at the most extreme setting
            int blocks = on && level == 0.0f && t == 0.5f ? 2 * (int)SR / 64 : (int)SR / 4 / 64;
            bool bounded = true;
            for(int b = 0; b < blocks; ++b){
              for(int i = 0; i < 64; ++i)
                in[i] = (b & 8) ? (i & 1 ? 1e6f : -1e6f) : rng.nextBipolar() * (b & 4 ? 1e6f : 1e3f);
              g.process(in, out, 64);
              float bound = nextafterf(FeedbackGovernor::BOUND * g.getCeiling(), INFINITY);
              bounded = bounded && boundedSamples(out, 64, bound);
            }
            CHECK(bounded);
          }
        }
      }
      // extreme finite settings, one at a time
      for(int which = 0; which < 5; ++which){
        for(float v : {1e30f, -1e30f, 0.0f, 1e-30f}){
          FeedbackGovernor g(SR);
          switch(which){
          case 0: g.setClipper(v, 1); break;
          case 1: g.setClipper(0.5f, v); break;
          case 2: g.setLimiter(v); break;
          case 3: g.setLimiter(0.3f, v, 0.2f); break;
          default: g.setLimiter(0.3f, 0, v); break;
          }
          bool finite = true;
          for(int b = 0; b < 40; ++b){
            for(int i = 0; i < 64; ++i)
              in[i] = rng.nextBipolar() * (b & 1 ? 1e6f : 2.0f);
            if(b < 20){
              g.process(in, out, 64);
            }else{
              for(int i = 0; i < 64; ++i)
                out[i] = g.process(in[i]);
            }
            float bound = nextafterf(FeedbackGovernor::BOUND * g.getCeiling(), INFINITY);
            finite = finite && boundedSamples(out, 64, bound);
          }
          CHECK(finite);
        }
      }
    }
  }
};
