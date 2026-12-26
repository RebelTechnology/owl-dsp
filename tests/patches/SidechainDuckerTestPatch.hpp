#include <memory>
#include "TestPatch.hpp"
#include "SidechainDucker.h"
#include "RandomLFO.h"

/*
 * Unit test for SidechainDucker.h: the detector's step response has the attack and
 * release time constants as set (and an attack of 0 jumps); the gain is 1,
 * bit-exact, below the threshold, the depth above the knee, a smooth
 * monotone curve inside it, within [10^(-depth/20), 1], and follows the
 * envelope through the SMOOTH one-pole; depth 0 passes
 * the wet signal bit-exact; block, gains() and stereo-linked processing
 * match the per-sample form; a setting changed while ducked ramps without
 * a step; a sine sidechain over the knee ducks by the depth; silence
 * flushes the detector to 0, and huge or random input stays finite.
 */
class SidechainDuckerTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;

  // samples from a step until the envelope crosses the fraction f of it
  static int crossing(SidechainDucker& d, float from, float to, float f){
    float target = from + f * (to - from);
    for(int n = 0; n < 10 * (int)SR; ++n){
      d.gain(to);
      float e = d.getEnvelope();
      if(to > from ? e >= target : e <= target)
        return n + 1;
    }
    return -1;
  }

  SidechainDuckerTestPatch(){
    {
      TEST("time constants");
      const float times[][2] = {{0.01f, 0.25f}, {0.001f, 0.05f}, {0.05f, 1.0f}};
      for(auto& t : times){
        SidechainDucker d(SR);
        d.setAttack(t[0]);
        d.setRelease(t[1]);
        // 1 - 1/e of the step at one time constant, to the sample (to 0.01 %
        // over 48000 samples of float rounding)
        int up = crossing(d, 0.0f, 0.5f, 1.0f - expf(-1.0f));
        CHECK(abs(up - (int)roundf(t[0] * SR)) <= max(1.0f, 1e-4f * t[0] * SR));
        for(int n = 0; n < 20 * t[0] * SR; ++n)
          d.gain(0.5f);
        int down = crossing(d, 0.5f, 0.0f, 1.0f - expf(-1.0f));
        CHECK(abs(down - (int)roundf(t[1] * SR)) <= max(1.0f, 1e-4f * t[1] * SR));
        debugMessage("attack/release samples", (float)up, (float)down);
      }
      SidechainDucker d(SR);
      d.setAttack(0);
      d.gain(0.3f);
      CHECK_EQUAL(d.getEnvelope(), 0.3f);
      d.gain(-0.7f);
      CHECK_EQUAL(d.getEnvelope(), 0.7f);
    }
    {
      TEST("gain law");
      SidechainDucker d(SR);
      d.setThreshold(0.1f, 12.0f);
      d.setDepth(12.0f);
      d.reset();
      float hi = 0.1f * powf(10.0f, 12.0f / 20.0f);
      float floor = powf(10.0f, -12.0f / 20.0f);
      // opaque(): -ffast-math may fold the input's rounding into law()'s multiply, which puts 0.1 a hair above
      // the threshold
      for(int i = 0; i <= 100; ++i)
        CHECK_EQUAL(d.law(opaque(i * 0.001f)), 1.0f);
      CHECK_CLOSE(d.law(hi * 1.001f), floor, 1e-6f);
      CHECK_CLOSE(d.law(5.0f), floor, 1e-6f);
      // the knee: half the depth (as a gain) at its middle, zero slope at
      // both ends, monotone, within bounds
      CHECK_CLOSE(d.law(0.5f * (0.1f + hi)), 1.0f - 0.5f * (1.0f - floor), 1e-5f);
      float h = 1e-4f * (hi - 0.1f);
      CHECK(1.0f - d.law(0.1f + h) < 1e-6f);
      CHECK(d.law(hi - h) - floor < 1e-6f);
      bool ok = true;
      float prev = 1.0f;
      for(int i = 0; i <= 2000; ++i){
        float g = d.law(i * 0.0005f);
        ok = ok && g <= prev && g >= floor - 1e-6f && g <= 1.0f;
        prev = g;
      }
      CHECK(ok);
      // the gain follows the envelope through the SMOOTH one-pole: after a
      // jump of e (attack 0) to v, the gain is the law of
      // v (1 - exp(-t / SMOOTH))
      d.setAttack(0);
      float v = 0.5f * (0.1f + hi), err = 0;
      for(int n = 1; n <= 0.01f * SR; ++n){
        float g = d.gain(v);
        err = max(err, fabsf(g - d.law(v * (1.0f - expf(-n / (SidechainDucker::SMOOTH * SR))))));
      }
      CHECK(err < 1e-5f);
      for(int i = 0; i < 0.05f * SR; ++i)
        d.gain(v);
      CHECK_CLOSE(d.getGain(), d.law(v), 1e-5f);
    }
    {
      TEST("depth 0 is bit-exact");
      SidechainDucker d(SR);
      d.setDepth(0);
      d.reset();
      RandomSource rng(3);
      bool exact = true;
      for(int n = 0; n < 48000; ++n){
        float w = rng.nextBipolar();
        exact = exact && d.process(2.0f * rng.nextBipolar(), w) == w;
      }
      CHECK(exact);
    }
    {
      TEST("block forms match per sample");
      const size_t N = 4096;
      std::unique_ptr<float[]> buffers(new float[9 * N]());
      float* sc = buffers.get();
      float *scR = sc + N, *wet = scR + N, *out = wet + N, *g = out + N, *l = g + N, *r = l + N, *ref = r + N,
            *refR = ref + N;
      RandomSource rng(9);
      for(size_t i = 0; i < N; ++i){
        float env = (i / 512) & 1 ? 0.8f : 0.02f;
        sc[i] = env * rng.nextBipolar();
        scR[i] = 0.5f * env * rng.nextBipolar();
        wet[i] = rng.nextBipolar();
      }
      SidechainDucker a(SR), b(SR), c(SR), s(SR), t(SR);
      for(size_t i = 0; i < N; ++i)
        ref[i] = a.process(sc[i], wet[i]);
      b.process(sc, wet, out, N);
      c.gains(sc, g, N);
      // under -ffast-math the forms may round a product differently: there within 4 ulps of 1
      auto eq = [](float x, float y){ return x == y || fastMathClose(x, y, 4 * FLT_EPSILON); };
      bool same = true;
      for(size_t i = 0; i < N; ++i)
        same = same && eq(out[i], ref[i]) && eq(wet[i] * g[i], ref[i]);
      CHECK(same);
      for(size_t i = 0; i < N; ++i){
        float k = s.gain(max(fabsf(sc[i]), fabsf(scR[i])));
        ref[i] = wet[i] * k;
        refR[i] = -0.5f * wet[i] * k;
        l[i] = wet[i];
        r[i] = -0.5f * wet[i];
      }
      t.process(sc, scR, l, r, N);
      same = true;
      for(size_t i = 0; i < N; ++i)
        same = same && eq(l[i], ref[i]) && eq(r[i], refR[i]);
      CHECK(same);
      // FloatArray form, in place
      SidechainDucker u(SR);
      for(size_t i = 0; i < N; ++i)
        l[i] = wet[i];
      u.process(FloatArray(sc, N), FloatArray(l, N), FloatArray(l, N));
      same = true;
      for(size_t i = 0; i < N; ++i)
        same = same && eq(l[i], out[i]);
      CHECK(same);
    }
    {
      TEST("settings ramp");
      SidechainDucker d(SR);
      d.setDepth(0);
      d.reset();
      for(int n = 0; n < 4800; ++n)
        d.gain(1.0f);
      CHECK_EQUAL(d.getGain(), 1.0f);
      d.setDepth(24);
      float prev = 1.0f, step = 0;
      for(int n = 0; n < 0.2f * SR; ++n){
        float g = d.gain(1.0f);
        step = max(step, fabsf(g - prev));
        prev = g;
      }
      // a one-pole of PARAM_TIME from 1 towards 10^(-24/20): the largest
      // step is the first, (1 - 10^(-1.2)) / (PARAM_TIME sr)
      CHECK(step < 1.0f / (SidechainDucker::PARAM_TIME * SR));
      CHECK_CLOSE(prev, powf(10.0f, -1.2f), 1e-3f);
      // a threshold moved 26 dB, past the level, lets the gain back up
      // smoothly; it crosses the knee in part of the ramp, so a little faster
      d.setThreshold(2.0f);
      step = 0;
      for(int n = 0; n < 0.2f * SR; ++n){
        float g = d.gain(1.0f);
        step = max(step, fabsf(g - prev));
        prev = g;
      }
      debugMessage("threshold ramp step", step);
      CHECK(step < 1.5f / (SidechainDucker::PARAM_TIME * SR));
      CHECK_CLOSE(prev, 1.0f, 1e-3f);
    }
    {
      TEST("sine sidechain ducks by the depth");
      const float depths[] = {6, 12, 24};
      for(float depth : depths){
        SidechainDucker d(SR);
        d.setDepth(depth);
        d.reset();
        float lo = 1, hi = 0;
        for(int n = 0; n < 2 * SR; ++n){
          float g = d.gain(0.5f * sinf(2 * M_PI * 1000 * n / SR));
          if(n >= SR){
            lo = min(lo, g);
            hi = max(hi, g);
          }
        }
        float floor = powf(10.0f, -depth / 20);
        CHECK_CLOSE(lo, floor, 1e-5f);
        CHECK_CLOSE(hi, floor, 1e-5f);
      }
    }
    {
      TEST("silence flushes, extremes stay finite");
      SidechainDucker d(SR);
      for(int n = 0; n < 4800; ++n)
        d.gain(1.0f);
      for(int n = 0; n < 60 * SR; ++n)
        d.gain(0.0f);
      CHECK_EQUAL(d.getEnvelope(), 0.0f);
      CHECK_EQUAL(d.getGain(), 1.0f);
      RandomSource rng(1);
      bool finite = true;
      for(int n = 0; n < 48000; ++n){
        float y = d.process((n & 1 ? 1e30f : 1e-30f) * rng.nextBipolar(), 1.0f);
        finite = finite && finiteSample(y) && y > 0.0f && y <= 1.0f;
      }
      CHECK(finite);
      SidechainDucker* p = SidechainDucker::create(SR);
      CHECK_EQUAL(p->getSampleRate(), SR);
      CHECK_EQUAL(p->getDepth(), SidechainDucker::DEFAULT_DEPTH);
      SidechainDucker::destroy(p);
    }
    {
      TEST("SidechainDucker: hot input at extreme settings, finite and bounded");
      // the gain is within [0, 1] for any finite sidechain, so the output is within the wet signal's level: +-1e6
      RandomSource rng(23);
      float sc[64], wet[64], out[64], right[64];
      for(int which = 0; which < 6; ++which){
        for(float v : {1e30f, -1e30f, 0.0f, 1e-30f}){
          SidechainDucker d(SR);
          switch(which){
          case 0: d.setThreshold(v); break;
          case 1: d.setThreshold(0.1f, v); break;
          case 2: d.setThreshold(v, v); break;
          case 3: d.setDepth(v); break;
          case 4: d.setAttack(v); break;
          default: d.setRelease(v); break;
          }
          // the longest run at one setting
          int blocks = which == 3 && v == 1e30f ? 2 * (int)SR / 64 : (int)SR / 20 / 64;
          bool bounded = true;
          for(int b = 0; b < blocks; ++b){
            for(int i = 0; i < 64; ++i){
              sc[i] = rng.nextBipolar() * (b & 4 ? 1e30f : b & 2 ? 1e-30f : 1.0f);
              wet[i] = right[i] = rng.nextBipolar() * 1e6f;
            }
            if(b & 1){
              d.process(sc, wet, out, 64);
            }else{
              d.process(sc, sc, wet, right, 64);
              memcpy(out, wet, sizeof(out));
            }
            bounded = bounded && boundedSamples(out, 64, 1e6f) && boundedSamples(right, 64, 1e6f);
          }
          CHECK(bounded);
          CHECK(finiteSample(d.getGain()) && d.getGain() >= 0.0f && d.getGain() <= 1.0f);
        }
      }
    }
  }
};
