#include "TestPatch.hpp"
#include "WavetableWarpOscillator.h"

/*
 * Unit test for WavetableWarpOscillator (WavetableWarpOscillator.h), against known answers:
 *  - at amount 0 every mode plays the bank as MipWavetableOscillator does, LATENCY
 *    samples later;
 *  - BEND on a sine is sin 2 pi (phi + (A / 2 pi)(sin 2 pi (phi - c) +
 *    sin 2 pi c)) sample by sample, and at c = 0 its harmonics are the
 *    Bessel sums J_{h-1}(A) + (-1)^h J_{h+1}(A);
 *  - FORMANT on a sine is the window times the mix of the integer ratios
 *    either side of r (smoothstep weights), sample by sample, at full and
 *    half window depth;
 *  - FORMANT on a saw is nearly the same either side of a whole ratio, and
 *    a sweep across ratios rendered in blocks is the sweep rendered sample
 *    by sample: no mip level steps;
 *  - SPECTRAL on a saw holds the saw's harmonics, at their amplitude, up to
 *    the level amount (levels - 1) octaves darker, and nothing above;
 *  - SYNC on a sine is sin 2 pi frac(r phi) away from the restarts;
 *  - the alias-to-signal ratio, unweighted, of every mode on a 2048-sample
 *    saw and a 256-sample square, on every note from MIDI 21 to 120, with
 *    the rendering of MipWavetableOscillatorTestPatch (a whole odd number of cycles
 *    in 2^16 samples, so the harmonic/alias split is exact): under -60 dB
 *    for the band-limited warps; SYNC's PolyBLEP restarts hold -34 dB to
 *    MIDI 96 and -19 dB at the top (a BlepOscillator saw hard-synced at the same
 *    ratio measures 2 to 8 dB worse below 5 kHz);
 *  - an amount ramped over blocks equals the same amounts set sample by
 *    sample, in every mode; through-zero FM; voices sharing a bank;
 *    bounded, finite output at the limits.
 */
class WavetableWarpOscillatorTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;
  static constexpr size_t BLOCK = 32;
  static constexpr size_t N = 65536;
  static constexpr size_t L = WavetableWarpOscillator::LATENCY;

  static void dfft(double* re, double* im, size_t n){
    for(size_t i = 1, j = 0; i < n; ++i){
      size_t bit = n >> 1;
      for(; j & bit; bit >>= 1)
        j ^= bit;
      j ^= bit;
      if(i < j){
        double t = re[i]; re[i] = re[j]; re[j] = t;
        t = im[i]; im[i] = im[j]; im[j] = t;
      }
    }
    for(size_t len = 2; len <= n; len <<= 1){
      double a = -2 * M_PI / len;
      double cr = cos(a), ci = sin(a);
      for(size_t i = 0; i < n; i += len){
        double wr = 1, wi = 0; // exp(i a k), by rotation
        for(size_t k = 0; k < len / 2; ++k){
          if(k){
            double t = wr * cr - wi * ci;
            wi = wr * ci + wi * cr;
            wr = t;
          }
          double br = re[i + k + len / 2], bi = im[i + k + len / 2];
          double tr = br * wr - bi * wi, ti = br * wi + bi * wr;
          re[i + k + len / 2] = re[i + k] - tr;
          im[i + k + len / 2] = im[i + k] - ti;
          re[i + k] += tr;
          im[i + k] += ti;
        }
      }
    }
  }

  /** J_n(x) by its series, for small x */
  static double besselJ(int n, double x){
    double sum = 0, term = 1;
    for(int k = 1; k <= n; ++k)
      term *= x / 2 / k;
    for(int m = 0; m < 30; ++m){
      sum += term;
      term *= -(x / 2) * (x / 2) / ((m + 1) * (double)(m + 1 + n));
    }
    return sum;
  }

  template<class O>
  static void render(O* osc, float* out, size_t n){
    for(size_t i = 0; i < n; i += BLOCK)
      osc->generate(FloatArray(out + i, min(BLOCK, n - i)));
  }

  static double noteFreq(double note){
    return 440.0 * pow(2.0, (note - 69) / 12);
  }
  static size_t cyclesFor(double f){
    size_t c = (size_t)(f * N / SR);
    return c | 1;
  }

  /** The spectrum of N samples of osc at c cycles in N, after a settling
   * render; returns alias over harmonic power (dB) */
  static double aliasRatio(WavetableWarpOscillator* osc, size_t c, float* buf, double* re, double* im){
    osc->setFrequency(c * SR / N);
    osc->reset();
    render(osc, buf, 4096);
    render(osc, buf, N);
    for(size_t i = 0; i < N; ++i){
      re[i] = buf[i];
      im[i] = 0;
    }
    dfft(re, im, N);
    double sig = 0, alias = 0;
    for(size_t k = 1; k <= N / 2; ++k){
      double p = re[k] * re[k] + im[k] * im[k];
      if(k % c == 0)
        sig += p;
      else
        alias += p;
    }
    return 10 * log10(alias / sig + 1e-30);
  }

  /** The phase of sample n at increment c / N cycles, in cycles */
  static double phaseAt(size_t n, size_t c){
    return (double)((n * c) % N) / N;
  }

  WavetableWarpOscillatorTestPatch(){
    float* buf = new float[N];
    float* ref = new float[N];
    double* re = new double[N];
    double* im = new double[N];
    float* src = new float[64 * 256];

    MipWavetableOscillator* sine = MipWavetableOscillator::create(SR, 1, 2048);
    MipWavetableOscillator* saw = MipWavetableOscillator::create(SR, 1, 2048);
    for(size_t i = 0; i < 2048; ++i)
      src[i] = 2.0f * i / 2048 - 1;
    saw->setFrame(0, src, 2048);
    for(size_t f = 0; f < 64; ++f)
      for(size_t i = 0; i < 256; ++i)
        src[f * 256 + i] = (1 - f / 63.0f) * (2.0f * i / 256 - 1) + (f / 63.0f) * (i < 128 ? 0.9f : -0.9f);
    MipWavetableOscillator* bank = MipWavetableOscillator::create(FloatArray(src, 64 * 256), 256, SR);
    MipWavetableOscillator* square = MipWavetableOscillator::create(SR, 1, 256);
    for(size_t i = 0; i < 256; ++i)
      src[i] = i < 128 ? 0.9f : -0.9f;
    square->setFrame(0, src, 256);

    {
      TEST("WavetableWarpOscillator: at amount 0 every mode is the bank, LATENCY samples late");
      double worst = 0;
      for(int m = 0; m < 4; ++m)
        for(MipWavetableOscillator* b : {saw, bank}){
          WavetableWarpOscillator* osc = WavetableWarpOscillator::create(b);
          osc->setMode((WavetableWarpOscillator::Mode)m);
          osc->setFrequency(440);
          osc->setPosition(0.4f);
          osc->reset();
          b->setFrequency(440);
          b->setPosition(0.4f);
          b->reset();
          render(osc, buf, 4096);
          render(b, ref, 4096);
          for(size_t i = 0; i < L; ++i)
            worst = fmax(worst, fabs(buf[i]));
          for(size_t i = L; i < 4096; ++i)
            worst = fmax(worst, fabs(buf[i] - ref[i - L]));
          // and with the position swept over blocks
          for(size_t i = 0; i < L; ++i)
            ref[i] = ref[4096 - L + i];
          for(int k = 0; k < 100; ++k){
            float p = 0.5f + 0.5f * sinf(k * 0.1f);
            osc->setPosition(p);
            b->setPosition(p);
            osc->generate(FloatArray(buf, BLOCK));
            b->generate(FloatArray(ref + L, BLOCK));
            for(size_t i = 0; i < BLOCK; ++i)
              worst = fmax(worst, fabs(buf[i] - ref[i]));
            for(size_t i = 0; i < L; ++i)
              ref[i] = ref[BLOCK + i];
          }
          WavetableWarpOscillator::destroy(osc);
        }
      CHECK(worst < 1e-6);
    }

    {
      TEST("WavetableWarpOscillator: BEND on a sine, sample by sample and its Bessel harmonics");
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(sine);
      osc->setMode(WavetableWarpOscillator::BEND);
      size_t c = 4097; // 3 kHz: level 4 of 11 at most, still a sine
      double worst = 0;
      for(float amt : {0.6f, -0.9f, 1.0f})
        for(float centre : {0.0f, 0.75f, 0.3f}){
          osc->setAmount(amt);
          osc->setBendCenter(centre);
          osc->setFrequency(c * SR / N);
          osc->reset();
          render(osc, buf, 8192);
          double a = WavetableWarpOscillator::BEND_MAX * amt;
          for(size_t n = L; n < 8192; ++n){
            double phi = phaseAt(n - L, c);
            double p = phi + a / (2 * M_PI) * (sin(2 * M_PI * (phi - centre)) + sin(2 * M_PI * centre));
            worst = fmax(worst, fabs(buf[n] - sin(2 * M_PI * p)));
          }
        }
      CHECK(worst < 2e-4);
      osc->setBendCenter(0);
      double worstH = 0;
      for(float amt : {0.5f, 1.0f}){
        c = 331;
        osc->setAmount(amt);
        osc->setFrequency(c * SR / N);
        osc->reset();
        render(osc, buf, N);
        for(size_t i = 0; i < N; ++i){
          re[i] = buf[i];
          im[i] = 0;
        }
        dfft(re, im, N);
        double a = WavetableWarpOscillator::BEND_MAX * amt;
        for(int h = 1; h <= 8; ++h){
          double got = 2 * sqrt(re[h * c] * re[h * c] + im[h * c] * im[h * c]) / N;
          double want = fabs(besselJ(h - 1, a) + (h & 1 ? -1 : 1) * besselJ(h + 1, a));
          worstH = fmax(worstH, fabs(got - want));
        }
      }
      CHECK(worstH < 1e-4);
      WavetableWarpOscillator::destroy(osc);
    }

    {
      TEST("WavetableWarpOscillator: FORMANT on a sine, the windowed integer-ratio mix");
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(sine);
      osc->setMode(WavetableWarpOscillator::FORMANT);
      size_t c = 683; // 500 Hz
      double worst = 0;
      for(float r : {2.5f, 1.5f, 3.0f, 7.2f}){
        osc->setAmount(WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::FORMANT, r));
        float rr = WavetableWarpOscillator::getRatio(WavetableWarpOscillator::FORMANT, osc->getAmount());
        CHECK_CLOSE(rr, r, 1e-5f);
        osc->setFrequency(c * SR / N);
        osc->reset();
        render(osc, buf, 8192);
        double n0 = floor(rr), x = rr - n0, depth = fmin(rr - 1, 1.0);
        x = x * x * (3 - 2 * x);
        for(size_t n = L; n < 8192; ++n){
          double phi = phaseAt(n - L, c);
          double w = 1 - depth * 0.5 * (1 - cos(2 * M_PI * phi));
          double y = (1 - x) * sin(2 * M_PI * n0 * phi) + x * sin(2 * M_PI * (n0 + 1) * phi);
          worst = fmax(worst, fabs(buf[n] - w * y));
        }
      }
      CHECK(worst < 2e-4);
      WavetableWarpOscillator::destroy(osc);
    }

    {
      TEST("WavetableWarpOscillator: FORMANT crosses a whole ratio without a level step");
      // On a saw, at notes where the levels for ratios n and n + 1
      // differ: either side of each whole ratio the output is nearly the
      // same; and a sweep across ratios 2.5 to 7.5 rendered in blocks (a
      // level ramped each chunk) equals it rendered sample by sample (a
      // level each sample): at a fixed frequency past ratio 2 a read's
      // level moves only where its weight is 0.
      double side = 0, sweep = 0;
      for(float f : {110.0f, 440.0f, 1500.0f}){
        WavetableWarpOscillator* a = WavetableWarpOscillator::create(saw);
        WavetableWarpOscillator* b = WavetableWarpOscillator::create(saw);
        a->setMode(WavetableWarpOscillator::FORMANT);
        b->setMode(WavetableWarpOscillator::FORMANT);
        a->setFrequency(f);
        b->setFrequency(f);
        for(int n = 2; n <= 7; ++n){
          a->setAmount(WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::FORMANT, n - 1e-4f));
          b->setAmount(WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::FORMANT, n + 1e-4f));
          a->reset();
          b->reset();
          render(a, buf, 2048);
          render(b, ref, 2048);
          for(size_t i = 0; i < 2048; ++i)
            side = fmax(side, fabs(buf[i] - ref[i]));
        }
        float lo = WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::FORMANT, 2.5f);
        float hi = WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::FORMANT, 7.5f);
        a->setAmount(lo);
        b->setAmount(lo);
        a->reset();
        b->reset();
        size_t blocks = 1500;
        for(size_t k = 0; k < blocks; ++k){
          float p0 = lo + (hi - lo) * k / blocks, p1 = lo + (hi - lo) * (k + 1) / blocks;
          a->setAmount(p1);
          a->generate(FloatArray(buf, BLOCK));
          for(size_t i = 0; i < BLOCK; ++i){
            b->setAmount(p0 + (p1 - p0) * (i + 1) / BLOCK);
            sweep = fmax(sweep, fabs(buf[i] - b->generate()));
          }
        }
        WavetableWarpOscillator::destroy(a);
        WavetableWarpOscillator::destroy(b);
      }
      CHECK(side < 2e-3);
      CHECK(sweep < 1e-4);
    }

    {
      TEST("WavetableWarpOscillator: SPECTRAL on a saw keeps the harmonics of the darker level");
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(saw);
      osc->setMode(WavetableWarpOscillator::SPECTRAL);
      size_t c = 1365; // 1000 Hz: level 6 alone (K = 16), as in MipWavetableOscillatorTestPatch
      size_t levels = saw->getLevels();
      CHECK_EQUAL(saw->getMip(c * SR / N), 6.0f);
      for(int oct : {0, 2, 4}){
        osc->setAmount((float)oct / (levels - 1));
        osc->setFrequency(c * SR / N);
        osc->reset();
        render(osc, buf, 4096);
        render(osc, buf, N);
        for(size_t i = 0; i < N; ++i){
          re[i] = buf[i];
          im[i] = 0;
        }
        dfft(re, im, N);
        size_t K = saw->getHarmonics(6 + oct);
        double worst = 0, above = 0;
        for(size_t h = 1; h <= K; ++h){
          double a = 2 * sqrt(re[h * c] * re[h * c] + im[h * c] * im[h * c]) / N;
          worst = fmax(worst, fabs(20 * log10(a * M_PI * h / 2)));
        }
        for(size_t h = K + 1; h * c <= N / 2; ++h)
          above += re[h * c] * re[h * c] + im[h * c] * im[h * c];
        CHECK(worst < 0.01);
        CHECK(sqrt(above) / N * M_PI < 1e-4);
      }
      // at amount 1, a sine
      osc->setAmount(1);
      osc->setFrequency(100);
      osc->reset();
      render(osc, buf, 4096);
      double worst = 0;
      for(size_t n = 1024; n < 4096; ++n)
        worst = fmax(worst, fabs(buf[n] + (2 / M_PI) * sin(2 * M_PI * 100 * (n - L) / SR)));
      CHECK(worst < 1e-3);
      WavetableWarpOscillator::destroy(osc);
    }

    {
      TEST("WavetableWarpOscillator: SYNC on a sine is sin 2 pi frac(r phi) between restarts");
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(sine);
      osc->setMode(WavetableWarpOscillator::SYNC);
      size_t c = 137; // 100 Hz
      double worst = 0;
      for(float r : {2.5f, 1.37f, 6.1f}){
        osc->setAmount(WavetableWarpOscillator::getAmountFor(WavetableWarpOscillator::SYNC, r));
        double rr = (uint32_t)(WavetableWarpOscillator::getRatio(WavetableWarpOscillator::SYNC, osc->getAmount()) * 65536) / 65536.0;
        osc->setFrequency(c * SR / N);
        osc->reset();
        render(osc, buf, 8192);
        for(size_t n = L; n < 8192; ++n){
          double phi = phaseAt(n - L, c);
          double fromWrap = phi * N / c; // samples since the restart
          double toWrap = (1 - phi) * N / c;
          if(fromWrap < 3 || toWrap < 3)
            continue;
          double p = rr * phi;
          worst = fmax(worst, fabs(buf[n] - sin(2 * M_PI * (p - floor(p)))));
        }
      }
      CHECK(worst < 2e-4);
      WavetableWarpOscillator::destroy(osc);
    }

    {
      TEST("WavetableWarpOscillator: alias under the targets across MIDI 21 to 120, every mode");
      // worst to MIDI 96 (2.1 kHz) and over the whole range; thresholds
      // just past the measured figures, as regression guards
      struct Case { WavetableWarpOscillator::Mode mode; float amount; double low, all; };
      const Case cases[] = {
        {WavetableWarpOscillator::BEND, 0.7f, -63, -63},
        {WavetableWarpOscillator::BEND, -1.0f, -60, -60},
        {WavetableWarpOscillator::FORMANT, 0.45f, -65.5, -65.5},
        {WavetableWarpOscillator::FORMANT, 1.0f, -63, -63},
        {WavetableWarpOscillator::SPECTRAL, 0.3f, -63, -63},
        {WavetableWarpOscillator::SYNC, 0.42f, -36.5, -24},
        {WavetableWarpOscillator::SYNC, 0.9f, -34, -19},
      };
      for(const Case& k : cases){
        double low = -1000, all = -1000;
        for(MipWavetableOscillator* t : {saw, square}){
          WavetableWarpOscillator* osc = WavetableWarpOscillator::create(t);
          osc->setMode(k.mode);
          osc->setAmount(k.amount);
          for(int note = 21; note <= 120; ++note){
            double r = aliasRatio(osc, cyclesFor(noteFreq(note)), buf, re, im);
            all = fmax(all, r);
            if(note <= 96)
              low = fmax(low, r);
          }
          WavetableWarpOscillator::destroy(osc);
        }
        CHECK(low < k.low);
        CHECK(all < k.all);
      }
    }

    {
      TEST("WavetableWarpOscillator: top notes ease the warp and stay audible");
      // past the bank's fade, every warp is limited to none: the bank
      // itself; just below it (16 kHz), nearly none, SYNC a ratio of 1.06
      // whose restart still steps
      double same = 0, near = 0, nearSync = 0, quiet = 1e30;
      for(int m = 0; m < 4; ++m)
        for(float amt : {1.0f, -1.0f, 0.5f}){
          WavetableWarpOscillator* osc = WavetableWarpOscillator::create(saw);
          osc->setMode((WavetableWarpOscillator::Mode)m);
          osc->setAmount(amt);
          for(float f : {20000.0f, 16000.0f, 8000.0f}){
            osc->setFrequency(f);
            osc->reset();
            saw->setFrequency(f);
            saw->setPosition(0);
            saw->reset();
            render(osc, buf, 2048);
            render(saw, ref, 2048);
            double d = 0;
            for(size_t i = L; i < 2048; ++i)
              d = fmax(d, fabs(buf[i] - ref[i - L]));
            if(f == 20000)
              same = fmax(same, d);
            else if(f == 16000 && m == WavetableWarpOscillator::SYNC)
              nearSync = fmax(nearSync, d);
            else if(f == 16000)
              near = fmax(near, d);
            else
              quiet = fmin(quiet, FloatArray(buf + 1024, 1024).getRms() / FloatArray(ref + 1024, 1024).getRms());
          }
          WavetableWarpOscillator::destroy(osc);
        }
      CHECK(same < 1e-6);
      CHECK(near < 1e-3);
      CHECK(nearSync < 0.2);
      CHECK(quiet > 0.5);
    }

    {
      TEST("WavetableWarpOscillator: an amount ramped over blocks equals it set sample by sample");
      // sines, so that the per-sample path's level changes (it picks a
      // level each sample, the block path each chunk) change only the
      // interpolation error
      double worst = 0;
      for(int m = 0; m < 4; ++m){
        WavetableWarpOscillator* a = WavetableWarpOscillator::create(sine);
        WavetableWarpOscillator* b = WavetableWarpOscillator::create(sine);
        a->setMode((WavetableWarpOscillator::Mode)m);
        b->setMode((WavetableWarpOscillator::Mode)m);
        a->setFrequency(220);
        b->setFrequency(220);
        float lo = m == WavetableWarpOscillator::BEND ? -1.0f : 0.0f;
        a->setAmount(lo);
        b->setAmount(lo);
        a->reset();
        b->reset();
        size_t blocks = 300;
        for(size_t k = 0; k < blocks; ++k){
          float p0 = lo + (1 - lo) * k / blocks, p1 = lo + (1 - lo) * (k + 1) / blocks;
          a->setAmount(p1);
          a->generate(FloatArray(buf, BLOCK));
          for(size_t i = 0; i < BLOCK; ++i){
            b->setAmount(p0 + (p1 - p0) * (i + 1) / BLOCK);
            worst = fmax(worst, fabs(buf[i] - b->generate()));
          }
        }
        WavetableWarpOscillator::destroy(a);
        WavetableWarpOscillator::destroy(b);
      }
      CHECK(worst < 1e-4);
    }

    {
      TEST("WavetableWarpOscillator: through-zero FM, and voices sharing a bank");
      for(int m = 0; m < 4; ++m){
        WavetableWarpOscillator* a = WavetableWarpOscillator::create(saw);
        WavetableWarpOscillator* b = WavetableWarpOscillator::create(saw);
        a->setMode((WavetableWarpOscillator::Mode)m);
        b->setMode((WavetableWarpOscillator::Mode)m);
        a->setAmount(0.4f);
        b->setAmount(0.4f);
        a->setFrequency(500);
        b->setFrequency(-500);
        a->reset();
        b->reset();
        float fm[BLOCK], y[BLOCK], z[BLOCK];
        for(size_t i = 0; i < BLOCK; ++i)
          fm[i] = -2;
        double worst = 0;
        for(int k = 0; k < 100; ++k){
          a->generate(FloatArray(y, BLOCK), FloatArray(fm, BLOCK));
          b->generate(FloatArray(z, BLOCK));
          for(size_t i = 0; i < BLOCK; ++i)
            worst = fmax(worst, fabs(y[i] - z[i]));
        }
        CHECK(worst < 1e-6);
        // two voices on one bank, rendered interleaved, are the same voice
        a->setFrequency(300);
        b->setFrequency(300);
        a->reset();
        b->reset();
        worst = 0;
        for(int k = 0; k < 100; ++k){
          a->generate(FloatArray(y, BLOCK));
          b->generate(FloatArray(z, BLOCK));
          for(size_t i = 0; i < BLOCK; ++i)
            worst = fmax(worst, fabs(y[i] - z[i]));
        }
        CHECK_EQUAL(worst, 0.0f);
        WavetableWarpOscillator::destroy(a);
        WavetableWarpOscillator::destroy(b);
      }
      // a rebuilt frame plays at once
      MipWavetableOscillator* t = MipWavetableOscillator::create(SR, 1, 2048);
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(t);
      CHECK(osc->getBank() == t);
      osc->setFrequency(440);
      osc->reset();
      render(osc, buf, 512);
      for(size_t i = 0; i < 2048; ++i)
        src[i] = 0;
      t->setFrame(0, src, 2048);
      render(osc, buf, 512);
      CHECK(FloatArray(buf + L, 512 - L).getRms() < 1e-7f);
      WavetableWarpOscillator::destroy(osc);
      MipWavetableOscillator::destroy(t);
    }

    {
      TEST("WavetableWarpOscillator: bounded and finite at the limits");
      bool finite = true;
      const float freqs[] = {0, 1, -1, 20, 440, -9000, 23999, -24000, 1e6f, -1e6f};
      for(int m = 0; m < 4; ++m){
        WavetableWarpOscillator* osc = WavetableWarpOscillator::create(bank);
        osc->setMode((WavetableWarpOscillator::Mode)m);
        for(float f : freqs)
          for(float a : {0.0f, 0.37f, 1.0f, -1.0f, -3.0f, 7.0f}){
            osc->setFrequency(f);
            osc->setAmount(a);
            osc->setPosition(a);
            render(osc, buf, 1024);
            for(size_t i = 0; i < 1024; ++i)
              finite = finite && finiteSample(buf[i]) && fabsf(buf[i]) < 2.0f;
          }
        float mod[BLOCK];
        for(size_t i = 0; i < BLOCK; ++i)
          mod[i] = i & 1 ? 1e6f : -1e6f;
        osc->setFrequency(1000);
        osc->setAmount(1);
        for(int k = 0; k < 10; ++k){
          osc->generate(FloatArray(buf, BLOCK), FloatArray(mod, BLOCK));
          for(size_t i = 0; i < BLOCK; ++i)
            finite = finite && finiteSample(buf[i]) && fabsf(buf[i]) < 2.0f;
        }
        WavetableWarpOscillator::destroy(osc);
      }
      CHECK(finite);
      WavetableWarpOscillator* osc = WavetableWarpOscillator::create(saw);
      osc->setBendCenter(1.25f);
      CHECK_CLOSE(osc->getBendCenter(), 0.25f, 1e-6f);
      osc->setPhase(float(M_PI));
      CHECK_CLOSE(osc->getPhase(), float(M_PI), 1e-6f);
      osc->reset();
      CHECK_EQUAL(osc->getPhase(), 0.0f);
      CHECK_EQUAL(WavetableWarpOscillator::getRatio(WavetableWarpOscillator::SYNC, 1), WavetableWarpOscillator::SYNC_MAX);
      CHECK_EQUAL(WavetableWarpOscillator::getRatio(WavetableWarpOscillator::FORMANT, 0), 1.0f);
      CHECK_EQUAL(WavetableWarpOscillator::getRatio(WavetableWarpOscillator::SPECTRAL, 0.5f), 1.0f);
      WavetableWarpOscillator::destroy(osc);
    }

    {
      // every setter at its extremes and past them, a block at a time, with FM up to +-1e30 (it scales the
      // increment, which is held to +-fs/2), in each mode, block and per-sample: the bank's frames swing +-1,
      // and the warped reads with their corrections stay within the bound of the test above
      TEST("WavetableWarpOscillator: hot input at extreme settings, finite and bounded");
      {
        // FORMANT's ratio becomes a table index: a NaN amount reads in bounds, and after a valid one and reset()
        // the output is finite
        WavetableWarpOscillator* osc = WavetableWarpOscillator::create(bank);
        osc->setMode(WavetableWarpOscillator::FORMANT);
        osc->setFrequency(440);
        float y[BLOCK];
        osc->setAmount(notANumber());
        osc->generate(FloatArray(y, BLOCK));
        osc->setAmount(0.5f);
        osc->reset();
        osc->generate(FloatArray(y, BLOCK));
        CHECK(boundedSamples(y, BLOCK, 2.0f));
        WavetableWarpOscillator::destroy(osc);
      }
      const float extremes[] = {1e30f, -1e30f, 0, 1e-30f, 24000, -24000, 3000};
      float fm[BLOCK], y[BLOCK];
      bool ok = true;
      for(int m = 0; m < 4; ++m){
        WavetableWarpOscillator* osc = WavetableWarpOscillator::create(bank);
        osc->setMode((WavetableWarpOscillator::Mode)m);
        for(int b = 0; b < 750; ++b){
          osc->setFrequency(extremes[b % 7]);
          osc->setAmount(extremes[(b / 7) % 7]);
          osc->setPosition(extremes[(b / 3) % 7]);
          osc->setBendCenter(extremes[(b / 5) % 7]);
          if(b % 11 == 0)
            osc->setPhase(extremes[(b / 11) % 7]);
          float level = b % 3 == 0 ? 0 : b % 3 == 1 ? 1e6f : 1e30f;
          for(size_t i = 0; i < BLOCK; ++i)
            fm[i] = hotSample(level);
          if(b % 4 == 3)
            for(size_t i = 0; i < BLOCK; ++i)
              y[i] = osc->generate(fm[i]);
          else
            osc->generate(FloatArray(y, BLOCK), FloatArray(fm, BLOCK));
          ok = ok && boundedSamples(y, BLOCK, 2.0f);
        }
        WavetableWarpOscillator::destroy(osc);
      }
      CHECK(ok);
    }

    MipWavetableOscillator::destroy(sine);
    MipWavetableOscillator::destroy(saw);
    MipWavetableOscillator::destroy(bank);
    MipWavetableOscillator::destroy(square);
    delete[] buf;
    delete[] ref;
    delete[] re;
    delete[] im;
    delete[] src;
  }
};
