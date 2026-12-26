#include "TestPatch.hpp"
#include "BlepOscillator.h"

/*
 * Unit test for BlepOscillator (BlepOscillator.h).
 *
 * Every waveform, quality, sync mode and through-zero FM matches a
 * brute-force reference: the naive waveform evaluated on a grid of M points
 * a sample, in double precision, with the same per-sample phase increments
 * and sync rules, convolved with the quality's kernel and delayed by its
 * latency. Increments are multiples of 2^-10, so the float phase is exact
 * and the comparison only sees the BLEP and BLAMP corrections. Also: the
 * frequency from the period, the pulse's mean against 2 pw - 1, block and
 * per-sample rendering agreeing, the unsynced fast path giving the general
 * loop's bits (through-zero FM chunks included), mix() giving generate()
 * and a gain ramp's bits, a PWM ramp within a
 * block making no step,
 * and bounded, finite output at the frequency limits, in either direction,
 * with full-depth FM and sync.
 */
class BlepOscillatorTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;
  static constexpr int M = 1024;
  // the paths' bits apart under -ffast-math: they round the phase differently, a bit at a time, and the running
  // phase carries it on, to an edge a fraction of a sample apart; an edge's place, the phase past it over the
  // increment, moves the most near a zero increment (FM through zero), up to 0.12 with GCC
  static constexpr float FAST_MATH_DIFF = 0.25f;

  struct Case {
    BlepOscillator::Waveform wave;
    BlepOscillator::Quality quality;
    BlepOscillator::SyncMode sync;
    float freq;   // Hz
    float master; // Hz
    float fmDepth; // through-zero FM index, a sine at fmFreq
    float fmFreq;
  };

  static double kernel(BlepOscillator::Quality q, double t){
    t = fabs(t);
    if(q == BlepOscillator::TWO_POINT)
      return t < 1 ? 1 - t : 0;
    if(t < 1)
      return (131 - 144 * t * t + 54 * t * t * t) / 213;
    if(t < 2)
      return (2 - t) * (2 - t) * (85 - 44 * t) / 213;
    return 0;
  }

  struct Ref {
    BlepOscillator::Waveform wave;
    BlepOscillator::SyncMode sync;
    double pw, window;
    double phase = 0, mphase = 0, dir = 1;
    double value() const {
      switch(wave){
      case BlepOscillator::SAW:
        return 2 * phase - 1;
      case BlepOscillator::PULSE:
        return phase < pw ? 1 : -1;
      default:
        return phase < 0.5 ? 4 * phase - 1 : 3 - 4 * phase;
      }
    }
    // advance by a fraction of a sample at slave increment dt (before dir)
    // and master increment mdt
    void advance(double dt, double mdt){
      phase += dir * dt;
      if(sync != BlepOscillator::SYNC_OFF){
        mphase += mdt;
        if(mphase >= 1){
          mphase -= 1;
          // the overshoot since the master's wrap, in phase
          double since = mdt > 0 ? mphase / mdt : 0;
          double back = since * dir * dt;
          double p = phase - back; // the slave phase at the reset
          p -= floor(p);
          if(sync == BlepOscillator::SYNC_REVERSE){
            dir = -dir;
            phase = p + since * dir * dt;
          }else{
            bool forward = dir * dt >= 0;
            if(sync == BlepOscillator::SYNC_HARD || (forward ? p >= 1 - window : p <= window))
              phase = (forward ? 0 : 1) + since * dir * dt;
          }
        }
      }
      phase -= floor(phase);
    }
  };

  /** Largest |BlepOscillator - reference| over n samples after the first 8 */
  static double compare(const Case& c, size_t n, float* out = nullptr){
    BlepOscillator* osc = BlepOscillator::create(c.freq, SR);
    osc->setWaveform(c.wave);
    osc->setQuality(c.quality);
    osc->setSyncMode(c.sync);
    osc->setSyncWindow(0.5f);
    osc->setPulseWidth(0.3f);
    osc->setSyncFrequency(c.master);
    const float mul = 1.0f / SR;
    const float nf = c.freq * mul;
    const float mdt = c.master * mul;
    Ref ref;
    ref.wave = c.wave;
    ref.sync = c.sync;
    ref.pw = 0.3f;
    ref.window = 0.5;
    // x[i * M + j]: the naive waveform at time i - 1 + (j + 0.5) / M
    double* x = new double[n * M];
    float* y = new float[n];
    for(size_t i = 0; i < n; ++i){
      float fm = c.fmDepth * sinf(2 * float(M_PI) * c.fmFreq * i / SR);
      float dt = clamp(nf * (1 + fm), -0.5f, 0.5f);
      y[i] = osc->generate(fm);
      for(int j = 0; j < M; ++j){
        ref.advance(0.5 * dt / M, 0.5 * mdt / M);
        x[i * M + j] = ref.value();
        ref.advance(0.5 * dt / M, 0.5 * mdt / M);
      }
    }
    int latency = osc->getLatency();
    int half = c.quality == BlepOscillator::FOUR_POINT ? 2 : 1;
    double worst = 0;
    for(size_t i = 8; i < n; ++i){
      double centre = (double)i - latency; // y[i] is the filtered x at this time
      double acc = 0;
      // grid points whose time is within half samples of centre
      long lo = (long)((centre - half + 1) * M) - 1, hi = (long)((centre + half + 1) * M) + 1;
      for(long g = max(lo, 0L); g < min(hi, (long)(n * M)); ++g){
        double t = (double)(g / M) - 1 + ((g % M) + 0.5) / M;
        acc += x[g] * kernel(c.quality, centre - t);
      }
      acc /= M;
      worst = max(worst, fabs(acc - y[i]));
      if(out)
        out[i] = y[i];
    }
    delete[] x;
    delete[] y;
    BlepOscillator::destroy(osc);
    return worst;
  }

  static bool finiteAndBounded(const float* y, size_t n, float bound){
    for(size_t i = 0; i < n; ++i)
      if(!(fabsf(y[i]) <= bound))
        return false;
    return true;
  }

  BlepOscillatorTestPatch(){
    // 2^-10 multiples of the sample rate: 37 * 46.875 Hz and 16 * 46.875 Hz
    const float F = 37 * SR / 1024, MF = 16 * SR / 1024;
    const BlepOscillator::Waveform waves[] = {BlepOscillator::SAW, BlepOscillator::PULSE, BlepOscillator::TRIANGLE};
    const BlepOscillator::Quality qualities[] = {BlepOscillator::TWO_POINT, BlepOscillator::FOUR_POINT};
    {
      TEST("BlepOscillator: free running, each waveform and quality, matches the reference");
      for(auto w : waves)
        for(auto q : qualities){
          CHECK(compare({w, q, BlepOscillator::SYNC_OFF, F, 0, 0, 0}, 1200) < 0.002);
          CHECK(compare({w, q, BlepOscillator::SYNC_OFF, -F, 0, 0, 0}, 1200) < 0.002);
          CHECK(compare({w, q, BlepOscillator::SYNC_OFF, 11 * SR / 1024, 0, 0, 0}, 1200) < 0.002);
        }
    }
    {
      TEST("BlepOscillator: hard, soft and reversing sync match the reference");
      const BlepOscillator::SyncMode modes[] = {BlepOscillator::SYNC_HARD, BlepOscillator::SYNC_SOFT, BlepOscillator::SYNC_REVERSE};
      for(auto m : modes)
        for(auto w : waves)
          for(auto q : qualities){
            CHECK(compare({w, q, m, F, MF, 0, 0}, 1200) < 0.002);
            CHECK(compare({w, q, m, 75 * SR / 1024, 7 * SR / 1024, 0, 0}, 1200) < 0.002);
          }
    }
    {
      TEST("BlepOscillator: through-zero FM matches the reference");
      for(auto w : waves)
        for(auto q : qualities){
          CHECK(compare({w, q, BlepOscillator::SYNC_OFF, F, 0, 2.0f, 431}, 1500) < 0.01);
          CHECK(compare({w, q, BlepOscillator::SYNC_HARD, F, MF, 1.5f, 431}, 1500) < 0.01);
        }
    }
    {
      TEST("BlepOscillator: the naive output is the waveform itself");
      BlepOscillator* osc = BlepOscillator::create(F, SR);
      osc->setQuality(BlepOscillator::NAIVE);
      CHECK_EQUAL(osc->getLatency(), 0);
      float p = 0;
      bool same = true;
      for(int i = 0; i < 1000; ++i){
        p += 37.0f / 1024;
        if(p >= 1)
          p -= 1;
        same = same && fabsf(osc->generate() - (2 * p - 1)) < 1e-6f;
      }
      CHECK(same);
      BlepOscillator::destroy(osc);
    }
    {
      TEST("BlepOscillator: frequency from the period, within 0.001%");
      const float freqs[] = {27.5f, 440, 4186, 15000, -440};
      for(float f : freqs){
        BlepOscillator* osc = BlepOscillator::create(f, SR);
        const double dt = fabs(f) / SR;
        double first = -1, last = -1, prev = 0;
        int count = 0;
        for(size_t i = 0; i < 48000 * 4; ++i){
          osc->generate();
          // the phase wraps once a cycle; interpolate the wrap's time
          double p = osc->getPhase() / (2 * M_PI);
          if(i > 0 && (f > 0 ? p < prev : p > prev)){
            double t = i - (f > 0 ? p : 1 - p) / dt;
            if(first < 0)
              first = t;
            last = t;
            count++;
          }
          prev = p;
        }
        CHECK_RELATIVE(fabs(f), (count - 1) * SR / (last - first), 1e-5);
        BlepOscillator::destroy(osc);
      }
    }
    {
      TEST("BlepOscillator: pulse mean is 2 pw - 1");
      const float widths[] = {0.05f, 0.3f, 0.5f, 0.9f};
      for(float pw : widths){
        BlepOscillator* osc = BlepOscillator::create(440, SR);
        osc->setWaveform(BlepOscillator::PULSE);
        osc->setPulseWidth(pw);
        osc->generate();
        double sum = 0;
        const int n = 48000; // 440 whole cycles
        for(int i = 0; i < n; ++i)
          sum += osc->generate();
        CHECK_CLOSE(sum / n, 2 * pw - 1, 2e-3);
        BlepOscillator::destroy(osc);
      }
    }
    {
      TEST("BlepOscillator: block and per-sample rendering agree");
      for(auto w : waves){
        BlepOscillator* a = BlepOscillator::create(1234.5f, SR);
        BlepOscillator* b = BlepOscillator::create(1234.5f, SR);
        a->setWaveform(w);
        b->setWaveform(w);
        a->setSyncMode(BlepOscillator::SYNC_HARD);
        b->setSyncMode(BlepOscillator::SYNC_HARD);
        a->setSyncFrequency(456.7f);
        b->setSyncFrequency(456.7f);
        a->generate();
        b->generate();
        FloatArray y = FloatArray::create(64);
        float worst = 0;
        for(int k = 0; k < 100; ++k){
          a->generate(y);
          for(int i = 0; i < 64; ++i)
            worst = max(worst, fabsf(y[i] - b->generate()));
        }
        CHECK(worst < 1e-5f);
        FloatArray::destroy(y);
        BlepOscillator::destroy(a);
        BlepOscillator::destroy(b);
      }
    }
    {
      // Hard sync with the master at 0 Hz never resets, so it renders the
      // unsynced waveform through the general loop: the unsynced fast path
      // must give the same bits, frequency ramps, FM through zero, negative
      // frequencies, pulse width changes and phase jumps included.
      TEST("BlepOscillator: the unsynced fast path matches the general loop to the bit");
      const BlepOscillator::Quality all[] = {BlepOscillator::NAIVE, BlepOscillator::TWO_POINT, BlepOscillator::FOUR_POINT};
      float ya[97], yb[97], fm[97];
      long differ = 0, total = 0;
      for(auto w : waves)
        for(auto q : all)
          for(int api = 0; api < 3; ++api){
            BlepOscillator* a = BlepOscillator::create(440, SR);
            BlepOscillator* b = BlepOscillator::create(440, SR);
            BlepOscillator* both[] = {a, b};
            for(BlepOscillator* o : both){
              o->setWaveform(w);
              o->setQuality(q);
              o->setPulseWidth(0.37f);
            }
            b->setSyncMode(BlepOscillator::SYNC_HARD);
            b->setSyncFrequency(0);
            uint32_t seed = 7 + api;
            auto rnd = [&seed]{
              seed = seed * 1664525u + 1013904223u;
              return (float)(seed >> 8) / (1 << 24);
            };
            for(int k = 0; k < 600; ++k){
              size_t n = 1 + 2 * (size_t)(rnd() * 48); // odd, 1 to 95
              float hz = 20 * powf(1000, rnd()) * (rnd() < 0.1f ? -1 : 1);
              float r = rnd();
              for(BlepOscillator* o : both){
                o->setFrequency(hz);
                if(r < 0.1f)
                  o->setPulseWidth(r * 10);
                else if(r > 0.98f)
                  o->setPhase(r * 40);
              }
              float depth = api == 1 ? 3 * rnd() : 0;
              for(size_t i = 0; i < n; ++i)
                fm[i] = api == 1 ? depth * sinf(0.05f * (k * 97 + i)) - 0.5f * depth
                  : hz * (1 + 0.5f * sinf(0.03f * (k * 97 + i)));
              for(BlepOscillator* o : both){
                float* y = o == a ? ya : yb;
                if(api == 0)
                  o->generate(FloatArray(y, n));
                else if(api == 1 && o == a){
                  // in place
                  memcpy(y, fm, n * sizeof(float));
                  o->generate(FloatArray(y, n), FloatArray(y, n));
                }else if(api == 1)
                  o->generate(FloatArray(y, n), FloatArray(fm, n));
                else
                  o->getSamples(FloatArray(y, n), FloatArray(fm, n));
              }
              for(size_t i = 0; i < n; ++i)
                differ += memcmp(ya + i, yb + i, sizeof(float)) != 0 && !fastMathClose(ya[i], yb[i], FAST_MATH_DIFF);
              total += n;
            }
            BlepOscillator::destroy(a);
            BlepOscillator::destroy(b);
          }
      CHECK_EQUAL(differ, 0);
      CHECK(total > 100000);
    }
    {
      // Through-zero FM chunks: increments of either sign in one chunk,
      // whole blocks backwards, zero increments and increments past fs/2
      // (held there), at pulse widths 0 and 1 too.
      TEST("BlepOscillator: the unsynced fast path matches the general loop to the bit through zero");
      const BlepOscillator::Quality all[] = {BlepOscillator::NAIVE, BlepOscillator::TWO_POINT, BlepOscillator::FOUR_POINT};
      float ya[128], yb[128], fm[128];
      long differ = 0, total = 0, mixed = 0, zeros = 0;
      for(auto w : waves)
        for(auto q : all)
          for(int api = 0; api < 2; ++api){
            BlepOscillator* a = BlepOscillator::create(440, SR);
            BlepOscillator* b = BlepOscillator::create(440, SR);
            BlepOscillator* both[] = {a, b};
            for(BlepOscillator* o : both){
              o->setWaveform(w);
              o->setQuality(q);
              o->setPulseWidth(0.63f);
            }
            b->setSyncMode(BlepOscillator::SYNC_HARD);
            b->setSyncFrequency(0);
            uint32_t seed = 101 + api;
            auto rnd = [&seed]{
              seed = seed * 1664525u + 1013904223u;
              return (float)(seed >> 8) / (1 << 24);
            };
            for(int k = 0; k < 400; ++k){
              size_t n = 1 + (size_t)(rnd() * 127);
              float hz = 20 * powf(1000, rnd()) * (rnd() < 0.3f ? -1 : 1);
              float r = rnd();
              for(BlepOscillator* o : both){
                o->setFrequency(hz);
                if(r < 0.05f)
                  o->setPulseWidth(r < 0.025f ? 0 : 1);
                else if(r < 0.1f)
                  o->setPulseWidth(r * 10);
              }
              float depth = 5 * rnd();
              int kind = (int)(rnd() * 3);
              for(size_t i = 0; i < n; ++i){
                float x = depth * sinf(0.05f * (k * 131 + i)) - 0.5f * depth;
                if(kind == 1 && rnd() < 0.2f)
                  x = -1; // a zero increment
                else if(kind == 2 && rnd() < 0.1f)
                  x = rnd() < 0.5f ? 200 : -200;
                // api 1: the same increments as frequencies in Hz
                fm[i] = api == 0 ? x : hz * (1 + x);
              }
              for(size_t i = 0; i < n; i += 32){
                bool neg = false, pos = false;
                for(size_t j = i; j < n && j < i + 32; ++j){
                  float f = api == 0 ? hz * (1 + fm[j]) : fm[j];
                  neg |= f < 0;
                  pos |= f > 0;
                  zeros += f == 0;
                }
                mixed += neg && pos;
              }
              for(BlepOscillator* o : both){
                float* y = o == a ? ya : yb;
                if(api == 0)
                  o->generate(FloatArray(y, n), FloatArray(fm, n));
                else
                  o->getSamples(FloatArray(y, n), FloatArray(fm, n));
              }
              for(size_t i = 0; i < n; ++i)
                differ += memcmp(ya + i, yb + i, sizeof(float)) != 0 && !fastMathClose(ya[i], yb[i], FAST_MATH_DIFF);
              total += n;
            }
            BlepOscillator::destroy(a);
            BlepOscillator::destroy(b);
          }
      CHECK_EQUAL(differ, 0);
      CHECK(mixed > 1000);
      CHECK(zeros > 1000);
    }
    {
      // mix() against generate() and the same gain ramp applied after it:
      // the saw's bits at either kernel, frequency ramps either side of
      // zero and phase jumps included, and nothing rendered where it
      // declines
      TEST("BlepOscillator: mix matches generate and a mix to the bit");
      const BlepOscillator::Quality all[] = {BlepOscillator::NAIVE, BlepOscillator::TWO_POINT, BlepOscillator::FOUR_POINT};
      float ya[128], yb[128], tmp[128];
      long differ = 0, total = 0, declined = 0, wrong = 0;
      for(auto w : waves)
        for(auto q : all)
          for(int sync = 0; sync < 2; ++sync){
            BlepOscillator* a = BlepOscillator::create(440, SR);
            BlepOscillator* b = BlepOscillator::create(440, SR);
            BlepOscillator* both[] = {a, b};
            for(BlepOscillator* o : both){
              o->setWaveform(w);
              o->setQuality(q);
              if(sync){
                o->setSyncMode(BlepOscillator::SYNC_HARD);
                o->setSyncFrequency(150);
              }
            }
            const bool fused = w == BlepOscillator::SAW && q != BlepOscillator::NAIVE && !sync;
            uint32_t seed = 211 + sync;
            auto rnd = [&seed]{
              seed = seed * 1664525u + 1013904223u;
              return (float)(seed >> 8) / (1 << 24);
            };
            for(int k = 0; k < 300; ++k){
              size_t n = 1 + (size_t)(rnd() * 127);
              float hz = 20 * powf(1000, rnd()) * (rnd() < 0.2f ? -1 : 1);
              float r = rnd();
              float g = rnd(), d = rnd() < 0.5f ? 0 : (rnd() - 0.5f) / n;
              for(BlepOscillator* o : both){
                o->setFrequency(hz);
                if(r > 0.95f)
                  o->setPhase(r * 40);
              }
              for(size_t i = 0; i < n; ++i)
                ya[i] = yb[i] = sinf(0.1f * (k * 128 + i));
              if(a->mix(ya, n, g, d)){
                wrong += !fused;
              }else{
                wrong += fused;
                ++declined;
                for(size_t i = 0; i < n; ++i)
                  differ += ya[i] != yb[i] && !fastMathClose(ya[i], yb[i], FAST_MATH_DIFF);
                a->generate(FloatArray(tmp, n));
                for(size_t i = 0; i < n; ++i)
                  ya[i] += (g + d * (i + 1)) * tmp[i];
              }
              b->generate(FloatArray(tmp, n));
              for(size_t i = 0; i < n; ++i)
                yb[i] += (g + d * (i + 1)) * tmp[i];
              for(size_t i = 0; i < n; ++i)
                differ += memcmp(ya + i, yb + i, sizeof(float)) != 0 && !fastMathClose(ya[i], yb[i], FAST_MATH_DIFF);
              total += n;
            }
            BlepOscillator::destroy(a);
            BlepOscillator::destroy(b);
          }
      CHECK_EQUAL(differ, 0);
      CHECK_EQUAL(wrong, 0);
      CHECK(declined > 0);
      CHECK(total > 50000);
    }
    {
      TEST("BlepOscillator: a pulse width change ramps over the block");
      BlepOscillator* osc = BlepOscillator::create(100, SR);
      osc->setWaveform(BlepOscillator::PULSE);
      FloatArray y = FloatArray::create(480);
      osc->generate(y);
      // the edge at pw moves by 0.1 of a cycle over the next 480 samples
      osc->setPulseWidth(0.6f);
      osc->generate(y);
      // the falling edge, which was at 240 samples into a cycle, is between
      // 240 and 288 (pw 0.5 to 0.6 at 480 samples a cycle, ramped)
      int edge = -1;
      for(int i = 1; i < 480; ++i)
        if(y[i - 1] > 0 && y[i] <= 0)
          edge = i;
      CHECK(edge > 240 && edge < 290);
      FloatArray::destroy(y);
      BlepOscillator::destroy(osc);
    }
    {
      TEST("BlepOscillator: bounded and finite at the limits");
      const size_t n = 48000;
      float* y = new float[n];
      for(auto w : waves)
        for(auto q : qualities){
          const BlepOscillator::SyncMode modes[] = {BlepOscillator::SYNC_OFF, BlepOscillator::SYNC_HARD, BlepOscillator::SYNC_SOFT, BlepOscillator::SYNC_REVERSE};
          for(auto m : modes){
            BlepOscillator* osc = BlepOscillator::create(SR, SR); // held to fs / 2
            osc->setWaveform(w);
            osc->setQuality(q);
            osc->setSyncMode(m);
            osc->setSyncFrequency(SR * 0.49f);
            uint32_t seed = 1;
            for(size_t i = 0; i < n; ++i){
              seed = seed * 1664525u + 1013904223u;
              float r = (float)(seed >> 8) / (1 << 24); // [0, 1)
              if(i % 64 == 0){
                osc->setFrequency((r - 0.5f) * SR * 1.2f);
                osc->setPulseWidth(r * 1.2f - 0.1f);
              }
              y[i] = osc->generate(8 * (r - 0.5f));
            }
            CHECK(finiteAndBounded(y, n, 2.5f));
            BlepOscillator::destroy(osc);
          }
        }
      delete[] y;
    }
    {
      TEST("BlepOscillator: setPhase and reset");
      BlepOscillator* osc = BlepOscillator::create(440, SR);
      osc->setPhase(float(M_PI));
      CHECK_CLOSE(osc->getPhase(), float(M_PI), 1e-6f);
      osc->setPhase(-float(M_PI) / 2);
      CHECK_CLOSE(osc->getPhase(), 1.5f * float(M_PI), 1e-5f);
      osc->reset();
      CHECK_EQUAL(osc->getPhase(), 0.0f);
      CHECK_EQUAL(osc->getSyncPhase(), 0.0f);
      BlepOscillator::destroy(osc);
    }
    {
      // every setter at its extremes and past them, a block at a time, with FM up to +-1e30 (it scales the
      // increment, which is held to +-fs/2), through each waveform and sync mode: the output stays within the
      // waveform's swing of +-1 and its corrections' overshoot
      TEST("BlepOscillator: hot input at extreme settings, finite and bounded");
      const float extremes[] = {1e30f, -1e30f, 0, 1e-30f, 24000, -24000, 3000};
      float fm[64], y[64];
      bool ok = true;
      float peak = 0;
      for(int w = 0; w < 3; ++w)
        for(int s = 0; s < 4; ++s){
          BlepOscillator* osc = BlepOscillator::create(SR);
          osc->setWaveform((BlepOscillator::Waveform)w);
          osc->setSyncMode((BlepOscillator::SyncMode)s);
          for(int b = 0; b < 125; ++b){
            osc->setQuality((BlepOscillator::Quality)(b % 3));
            osc->setFrequency(extremes[b % 7]);
            osc->setPulseWidth(extremes[(b / 7) % 7]);
            osc->setSyncFrequency(extremes[(b / 3) % 7]);
            osc->setSyncWindow(extremes[(b / 5) % 7]);
            if(b % 11 == 0)
              osc->setPhase(extremes[(b / 11) % 7]);
            float level = b % 3 == 0 ? 0 : b % 3 == 1 ? 1e6f : 1e30f;
            for(size_t i = 0; i < 64; ++i)
              fm[i] = hotSample(level);
            if(b % 4 == 3)
              for(size_t i = 0; i < 64; ++i)
                y[i] = osc->generate(fm[i]);
            else
              osc->generate(FloatArray(y, 64), FloatArray(fm, 64));
            ok = ok && boundedSamples(y, 64, 4);
            for(size_t i = 0; i < 64; ++i)
              peak = max(peak, fabsf(y[i]));
          }
          BlepOscillator::destroy(osc);
        }
      debugMessage("hot input: peak", peak);
      CHECK(ok);
    }
  }
};
