#include "TestPatch.hpp"
#include "ModalResonatorBank.h"
#include "RandomLFO.h"

/*
 * Unit test for ModalResonatorBank (ModalResonatorBank.h).
 *
 * Each mode's frequency and T60, measured from the impulse response (zero
 * crossings; the energy drop between two windows), are within 1% of the set
 * values, and its amplitude is b g; so are T60s of 30, 100 and 300 s. Lossless modes hold their level (the
 * amplitude through successive samples) within 0.15 dB over ten minutes, either way. A whole-table change and a
 * smaller mode count leave no step in the output. setPlate() gives the thin-plate f_mn,
 * sorted, with the T60 law, the count a brute-force enumeration gives, and
 * the bounds. Steady output does not depend on the block length, and
 * in-place processing matches. Ramped calls (table and count changes) are
 * the sum of one-mode banks to within rounding.
 */
class ModalResonatorBankTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;

  // Impulse of amplitude a into the bank, n samples of the left output, in
  // blocks of len
  static void impulse(ModalResonatorBank* bank, float* y, size_t n, size_t len = 32, float a = 1){
    float* in = new float[len];
    float* r = new float[len];
    for(size_t i = 0; i < n; i += len){
      size_t k = min(len, n - i);
      memset(in, 0, len * sizeof(float));
      if(i == 0)
        in[0] = a;
      bank->process(in, y + i, r, k);
    }
    delete[] in;
    delete[] r;
  }

  // Frequency from the zero crossings of y[from, to), linearly interpolated
  static double crossingFrequency(const float* y, size_t from, size_t to){
    double first = -1, last = -1;
    int crossings = 0;
    for(size_t i = from + 1; i < to; ++i){
      if((y[i - 1] < 0) != (y[i] < 0) && y[i] != y[i - 1]){
        double t = i - 1 + y[i - 1] / (double)(y[i - 1] - y[i]);
        if(first < 0)
          first = t;
        last = t;
        crossings++;
      }
    }
    return crossings > 1 ? 0.5 * (crossings - 1) * SR / (last - first) : 0;
  }

  static double windowEnergy(const float* y, size_t from, size_t w){
    double e = 0;
    for(size_t i = from; i < from + w; ++i)
      e += (double)y[i] * y[i];
    return e;
  }

  // T60 from the energy drop between windows of w samples at from and from + span
  static double energyT60(const float* y, size_t from, size_t span, size_t w){
    double drop = 10 * log10(windowEnergy(y, from, w) / windowEnergy(y, from + span, w));
    return 60.0 * span / SR / drop;
  }

  static double peak(const float* y, size_t from, size_t to){
    double p = 0;
    for(size_t i = from; i < to; ++i)
      p = max(p, (double)fabsf(y[i]));
    return p;
  }

  // The largest |second difference| within w of at, relative to the largest
  // elsewhere after the onset: a step or a kink at the change stands out
  static double stepRatio(const float* y, size_t n, size_t at, size_t w){
    double near = 0, far = 0;
    size_t farCount = 0;
    for(size_t i = 512; i < n; ++i){
      double d = fabs((double)y[i] - 2.0 * y[i - 1] + y[i - 2]);
      if(i + w > at && i < at + w)
        near = max(near, d);
      else{
        far = max(far, d);
        farCount++;
      }
    }
    return farCount ? near / far : 0;
  }

  ModalResonatorBankTestPatch(){
    {
      TEST("ModalResonatorBank: mode frequency, T60 and amplitude within 1%");
      const float f[] = {30, 110, 440, 1000, 3300, 7000, 12000, 19000};
      const float t60[] = {6, 3, 2, 1.5f, 0.8f, 0.5f, 0.3f, 0.25f};
      const size_t modes = sizeof(f) / sizeof(f[0]);
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      double worstF = 0, worstT = 0, worstA = 0;
      for(size_t k = 0; k < modes; ++k){
        for(size_t j = 0; j < modes; ++j)
          bank->setMode(j, f[j], t60[j], j == k ? 0.5f : 0, j == k ? 0.8f : 0, 0);
        bank->reset();
        // the span drops 36 dB; the windows hold many periods
        size_t span = (size_t)(0.6f * t60[k] * SR);
        size_t w = max((size_t)(8 * SR / f[k]), (size_t)1024);
        size_t n = span + w + 1;
        float* y = new float[n];
        impulse(bank, y, n);
        double fm = crossingFrequency(y, 0, span);
        double tm = energyT60(y, 0, span, w);
        // amplitude over the first period, less the decay: against b g
        size_t period = (size_t)(32 * SR / f[k]) + 2;
        double am = 0;
        for(size_t i = 0; i < period; ++i)
          am = max<double>(am, fabs(y[i]) * pow(10.0, 3.0 * i / (t60[k] * SR)));
        worstF = max(worstF, fabs(fm / f[k] - 1));
        worstT = max(worstT, fabs(tm / t60[k] - 1));
        worstA = max(worstA, fabs(am / (0.5 * 0.8) - 1));
        if(fabs(fm / f[k] - 1) > 0.01 || fabs(tm / t60[k] - 1) > 0.01)
          debugMessage("mode, f, t60", (float)k, (float)fm, (float)tm);
        delete[] y;
      }
      CHECK(worstF < 0.01);
      CHECK(worstT < 0.01);
      CHECK(worstA < 0.01);
      debugMessage("worst f, t60, amplitude error", (float)worstF, (float)worstT, (float)worstA);
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("ModalResonatorBank: long T60s (30, 100, 300 s) within 1%");
      // r is within a few float steps of 1 here: a float r alone is up to
      // 12% off at 229 s. Energy over a second at 1 s and after 0.6 T60
      // (36 dB down): equal windows of an exponential decay, so the ratio
      // is the decay's.
      const float f[] = {130.8128f, 1000, 9000};
      const float t60[] = {30, 100, 300};
      const size_t len = 64, w = (size_t)SR;
      float x[len], y[len], r[len];
      double worst = 0;
      for(float tk : t60){
        for(float fk : f){
          ModalResonatorBank* bank = ModalResonatorBank::create(SR, 1);
          bank->setMode(0, fk, tk, 1, 1, 0);
          bank->reset();
          const size_t from = (size_t)SR, to = from + (size_t)(0.6f * tk * SR);
          double e0 = 0, e1 = 0;
          for(size_t pos = 0; pos < to + w; pos += len){
            memset(x, 0, sizeof(x));
            x[0] = pos == 0;
            bank->process(x, y, r, len);
            for(size_t i = 0; i < len; ++i){
              size_t t = pos + i;
              if(t >= from && t < from + w)
                e0 += (double)y[i] * y[i];
              else if(t >= to && t < to + w)
                e1 += (double)y[i] * y[i];
            }
          }
          double tm = 60.0 * (to - from) / SR / (10 * log10(e0 / e1));
          double err = fabs(tm / tk - 1);
          if(err > 0.01)
            debugMessage("long T60: f, set, measured", fk, tk, (float)tm);
          worst = max(worst, err);
          ModalResonatorBank::destroy(bank);
        }
      }
      CHECK(worst < 0.01);
      debugMessage("long T60 (30-300 s): worst error", (float)worst);
    }
    {
      TEST("ModalResonatorBank: lossless modes hold their level for 10 minutes");
      // single-precision rounding moves the level of a lossless mode a
      // little. At a simple fraction of the rate (16 kHz is 1/3, 7680 Hz
      // 4/25, 15 kHz 5/16) the rounding errors repeat with the phase and add
      // up linearly, either way, and which products the compiler fuses
      // (FMA) changes them: up to about 0.13 dB over ten minutes.
      // The level is the amplitude of the sinusoid through two successive
      // outputs, A^2 = (y0^2 + y1^2 - 2 cos(theta) y0 y1) / sin^2(theta),
      // cos(theta) = 1 - e^2 / 2 (the trace of the mode's matrix over 2), not
      // the largest sample: at 21 kHz, 7/16 of the rate, the samples fall on
      // 16 phases of the cycle, which creep past the crest, so the largest
      // sample of a second moves by up to 0.17 dB at a constant level.
      const float f[] = {20, 250, 1234.5f, 5000, 7680, 9000, 15000, 16000, 21000};
      const size_t modes = sizeof(f) / sizeof(f[0]);
      const size_t len = 128;
      const size_t blocks = (size_t)(600 * SR) / len, sec = (size_t)SR / len;
      const double limit = 0.15, bound = pow(10.0, limit / 20);
#ifdef __FAST_MATH__
      // reassociated as well as fused: up to about 0.26 dB
      const double driftLimit = 0.4;
#else
      const double driftLimit = limit;
#endif
      float x[len], y[len], r[len];
      double worstDrift = 0, worstPeak = 0;
      for(size_t k = 0; k < modes; ++k){
        ModalResonatorBank* bank = ModalResonatorBank::create(SR, 1);
        bank->setMode(0, f[k], 0, 1, 1, 1);
        bank->reset();
        const double e = 2 * sinf((float)M_PI * f[k] / SR);
        const double c = 1 - e * e / 2, s2 = 1 - c * c;
        double first = 0, last = 0, whole = 0, prev = 0;
        for(size_t b = 0; b < blocks; ++b){
          memset(x, 0, sizeof(x));
          x[0] = b == 0;
          bank->process(x, y, r, len);
          for(size_t i = b == 0; i < len; ++i){
            double y0 = i ? y[i - 1] : prev, y1 = y[i];
            double a = sqrt((y0 * y0 + y1 * y1 - 2 * c * y0 * y1) / s2);
            if(b < sec)
              first += a;
            if(b >= blocks - sec)
              last += a;
            whole = max(whole, a);
          }
          prev = y[len - 1];
        }
        first /= sec * len - 1;
        last /= sec * len;
        double drift = 20 * log10(last / first);
        CHECK(fabs(drift) < driftLimit);
        CHECK(whole <= first * bound);
        CHECK(fabs(first - 1) < 0.01);
        worstDrift = max(worstDrift, fabs(drift));
        worstPeak = max<double>(worstPeak, 20 * log10(whole / first));
        ModalResonatorBank::destroy(bank);
      }
      debugMessage("lossless, 10 min: worst drift, worst level over the first second's (dB)",
                   (float)worstDrift, (float)worstPeak);
    }
    {
      TEST("ModalResonatorBank: bounded under full-scale noise at every T60");
      const size_t modes = 64;
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      RandomSource rng(3);
      for(size_t k = 0; k < modes; ++k){
        float t = k % 4 == 0 ? 0 : 0.1f * (k + 1);
        float g = 1.0f / modes;
        bank->setMode(k, 40 + 300 * k, t, 1, g, -g);
      }
      bank->reset();
      const size_t len = 32;
      float x[len], l[len], r[len];
      bool finite = true;
      double top = 0;
      for(int b = 0; b < (int)(20 * SR / len); ++b){
        for(size_t i = 0; i < len; ++i)
          x[i] = b < (int)(SR / len) ? rng.nextBipolar() : 0;
        bank->process(x, l, r, len);
        for(size_t i = 0; i < len; ++i){
          finite = finite && is_finite(l[i]) && is_finite(r[i]);
          top = max(top, (double)max(fabsf(l[i]), fabsf(r[i])));
        }
      }
      CHECK(finite);
      // a resonator's state is bounded by its input's sum over the decay;
      // here a lossless mode's amplitude random-walks: sqrt(N) for N inputs
      CHECK(top < sqrt(SR) * 4);
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("ModalResonatorBank: a whole-table change leaves no step");
      const size_t modes = 16, len = 32;
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      ModalMode a[modes], b[modes];
      for(size_t k = 0; k < modes; ++k){
        a[k] = {60.0f + 97 * k, 0, 1, 1.0f / modes, 0.5f / modes};
        b[k] = {85.0f + 131 * k, 0, 0.3f, -0.7f / modes, 1.0f / modes};
      }
      bank->setModes(a, modes);
      bank->reset();
      const size_t n = 8192, at = 4096;
      float* y = new float[n];
      float* yr = new float[n];
      float in[len], r[len];
      for(size_t i = 0; i < n; i += len){
        memset(in, 0, sizeof(in));
        if(i == 0)
          in[0] = 1;
        if(i == at)
          bank->setModes(b, modes);
        bank->process(in, y + i, r, len);
        memcpy(yr + i, r, sizeof(r));
      }
      double ratio = stepRatio(y, n, at, len);
      double ratioR = stepRatio(yr, n, at, len);
      CHECK(ratio < 1.5);
      CHECK(ratioR < 1.5);
      // the measure sees a step of a tenth of the output's peak
      float* z = new float[n];
      memcpy(z, y, n * sizeof(float));
      double p = peak(y, 0, n);
      for(size_t i = at; i < n; ++i)
        z[i] += 0.1f * (float)p;
      CHECK(stepRatio(z, n, at, len) > 3);
      debugMessage("table change: step ratio left, right", (float)ratio, (float)ratioR);
      delete[] y;
      delete[] yr;
      delete[] z;
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("ModalResonatorBank: a smaller mode count fades the dropped modes out");
      const size_t modes = 8, len = 32;
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      for(size_t k = 0; k < modes; ++k)
        bank->setMode(k, 200.0f + 150 * k, 0, 1, 0.1f, 0.1f);
      CHECK_EQUAL(bank->getModeCount(), modes);
      bank->reset();
      const size_t n = 4096, at = 2048;
      float* y = new float[n];
      float in[len], r[len];
      for(size_t i = 0; i < n; i += len){
        memset(in, 0, sizeof(in));
        if(i == 0)
          in[0] = 1;
        if(i == at)
          bank->setModeCount(3);
        bank->process(in, y + i, r, len);
      }
      CHECK(stepRatio(y, n, at, len) < 1.5);
      CHECK_EQUAL(bank->getModeCount(), (size_t)3);
      // the remaining output is the three modes alone
      ModalResonatorBank* ref = ModalResonatorBank::create(SR, 3);
      for(size_t k = 0; k < 3; ++k)
        ref->setMode(k, 200.0f + 150 * k, 0, 1, 0.1f, 0.1f);
      ref->reset();
      float* z = new float[n];
      impulse(ref, z, n, len);
      double diff = 0;
      for(size_t i = at + len; i < n; ++i)
        diff = max(diff, (double)fabsf(y[i] - z[i]));
      CHECK(diff < 1e-5);
      // raising the count again brings the modes back silent, then ramped
      bank->setModeCount(modes);
      memset(in, 0, sizeof(in));
      bank->process(in, y, r, len);
      float y1 = y[len - 1];
      ref->process(in, z, r, len);
      CHECK(fabsf(y1 - z[len - 1]) < 1e-5);
      delete[] y;
      delete[] z;
      ModalResonatorBank::destroy(bank);
      ModalResonatorBank::destroy(ref);
    }
    {
      TEST("ModalResonatorBank: steady output does not depend on the block length; in place");
      const size_t modes = 9, n = 3000;
      float* ref = new float[n];
      float* y = new float[n];
      const size_t lens[] = {32, 1, 7, 128, 500};
      for(size_t li = 0; li < sizeof(lens) / sizeof(lens[0]); ++li){
        ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
        for(size_t k = 0; k < modes; ++k)
          bank->setMode(k, 100.0f + 777 * k, 0.5f + k, 1, 0.2f, 0.1f);
        bank->reset();
        impulse(bank, li == 0 ? ref : y, n, lens[li]);
        if(li > 0){
          double diff = 0;
          for(size_t i = 0; i < n; ++i)
            diff = max(diff, (double)fabsf(y[i] - ref[i]));
          CHECK(diff == 0);
        }
        ModalResonatorBank::destroy(bank);
      }
      // in place: the input buffer is the left output
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      for(size_t k = 0; k < modes; ++k)
        bank->setMode(k, 100.0f + 777 * k, 0.5f + k, 1, 0.2f, 0.1f);
      bank->reset();
      float buf[64], r[64];
      double diff = 0;
      for(size_t i = 0; i + 64 <= n; i += 64){
        memset(buf, 0, sizeof(buf));
        if(i == 0)
          buf[0] = 1;
        bank->process(buf, buf, r, 64);
        for(size_t j = 0; j < 64; ++j)
          diff = max(diff, (double)fabsf(buf[j] - ref[i + j]));
      }
      CHECK(diff == 0);
      delete[] ref;
      delete[] y;
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("ModalResonatorBank: processMono is process()'s left output, ramps and in place too");
      const size_t modes = 9, n = 4000, block = 50;
      float* in = new float[n];
      float* left = new float[n];
      float* right = new float[n];
      float* mono = new float[n];
      uint32_t seed = 12345;
      for(size_t i = 0; i < n; ++i){
        seed = seed * 1664525u + 1013904223u;
        in[i] = (int32_t)seed * (1.0f / 2147483648.0f);
      }
      ModalResonatorBank* a = ModalResonatorBank::create(SR, modes);
      ModalResonatorBank* b = ModalResonatorBank::create(SR, modes);
      for(ModalResonatorBank* bank : {a, b}){
        for(size_t k = 0; k < modes; ++k)
          bank->setMode(k, 100.0f + 531 * k, 0.3f + k, 0.01f, 0.2f, 0.7f);
        bank->reset();
      }
      for(size_t i = 0; i < n; i += block){
        if(i == 1000 || i == 2500){
          // a ramped block, and a smaller count whose dropped modes fade
          for(ModalResonatorBank* bank : {a, b}){
            for(size_t k = 0; k < modes; ++k)
              bank->setMode(k, 150.0f + 401 * k, 1.0f + k, 0.02f, 0.5f, 0.1f);
            if(i == 2500)
              bank->setModeCount(modes - 4);
          }
        }
        a->process(in + i, left + i, right + i, block);
        // in place, from a copy of the input
        memcpy(mono + i, in + i, block * sizeof(float));
        b->processMono(mono + i, mono + i, block);
      }
      double diff = 0;
      for(size_t i = 0; i < n; ++i)
        diff = max(diff, (double)fabsf(mono[i] - left[i]));
      CHECK(diff == 0);
      delete[] in;
      delete[] left;
      delete[] right;
      delete[] mono;
      ModalResonatorBank::destroy(a);
      ModalResonatorBank::destroy(b);
    }
    {
      // A one-mode bank runs its mode alone, one mode at a time as a ramped
      // call did before modes went in pairs there: the bank is their sum, to
      // within the rounding of the sum's order
      TEST("ModalResonatorBank: ramped calls are the sum of one-mode banks");
      const size_t modes = 11, n = 6000;
      float* in = new float[n];
      uint32_t seed = 777;
      for(size_t i = 0; i < n; ++i){
        seed = seed * 1664525u + 1013904223u;
        in[i] = (int32_t)seed * (0.1f / 2147483648.0f);
      }
      ModalMode a[modes], b[modes];
      for(size_t k = 0; k < modes; ++k){
        a[k] = {100.0f + 331 * k, 0.4f + 0.3f * k, 0.5f + 0.01f * k, 0.2f, 0.7f};
        b[k] = {130.0f + 287 * k, 2.0f + k, 0.3f, -0.4f, 0.1f};
      }
      float* left = new float[n];
      float* right = new float[n];
      float* sumL = new float[n];
      float* sumR = new float[n];
      float* yl = new float[n];
      float* yr = new float[n];
      const size_t blocks[] = {32, 7, 100};
      for(size_t block : blocks){
        for(int mono = 0; mono < 2; ++mono){
          ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
          ModalResonatorBank* one[modes];
          for(size_t k = 0; k < modes; ++k)
            one[k] = ModalResonatorBank::create(SR, 1);
          // each change at a block: a table, a smaller count, the count back
          auto change = [&](size_t j){
            if(j % 3 == 1){
              bank->setModes(j % 2 ? b : a, modes);
              for(size_t k = 0; k < modes; ++k)
                one[k]->setModes((j % 2 ? b : a) + k, 1);
            }
            if(j % 7 == 3){
              bank->setModeCount(modes - 4);
              for(size_t k = modes - 4; k < modes; ++k)
                one[k]->setModeCount(0);
            }
            if(j % 7 == 5){
              bank->setModeCount(modes);
              for(size_t k = modes - 4; k < modes; ++k)
                one[k]->setModeCount(1);
            }
          };
          bank->setModes(a, modes);
          bank->reset();
          for(size_t k = 0; k < modes; ++k){
            one[k]->setModes(a + k, 1);
            one[k]->reset();
          }
          memset(sumL, 0, n * sizeof(float));
          memset(sumR, 0, n * sizeof(float));
          for(size_t i = 0, j = 0; i < n; i += block, ++j){
            size_t len = min(block, n - i);
            change(j);
            if(mono)
              bank->processMono(in + i, left + i, len);
            else
              bank->process(in + i, left + i, right + i, len);
            for(size_t k = 0; k < modes; ++k){
              if(mono)
                one[k]->processMono(in + i, yl + i, len);
              else
                one[k]->process(in + i, yl + i, yr + i, len);
              for(size_t s = i; s < i + len; ++s){
                sumL[s] += yl[s];
                if(!mono)
                  sumR[s] += yr[s];
              }
            }
          }
          double diff = 0, p = peak(sumL, 0, n);
          for(size_t i = 0; i < n; ++i){
            diff = max(diff, (double)fabsf(left[i] - sumL[i]));
            if(!mono)
              diff = max(diff, (double)fabsf(right[i] - sumR[i]));
          }
          CHECK(p > 0.1);
          CHECK(diff < 4e-6 * p);
          if(!(diff < 4e-6 * p))
            debugMessage("ramped: block, mono, difference of peak", (float)block, (float)mono, (float)(diff / p));
          ModalResonatorBank::destroy(bank);
          for(size_t k = 0; k < modes; ++k)
            ModalResonatorBank::destroy(one[k]);
        }
      }
      delete[] in;
      delete[] left;
      delete[] right;
      delete[] sumL;
      delete[] sumR;
      delete[] yl;
      delete[] yr;
    }
    {
      TEST("ModalResonatorBank: setPlate gives the thin-plate modes");
      PlateModel p;
      const size_t modes = 200;
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      size_t got = bank->setPlate(p);
      CHECK_EQUAL(got, modes);
      CHECK_EQUAL(bank->getModeCount(), modes);
      double h = p.thickness;
      double d = p.youngs * h * h * h / (12 * (1 - (double)p.poisson * p.poisson));
      double a = 0.5 * M_PI * sqrt(d / (p.density * h));
      CHECK_CLOSE(bank->getPlateCoefficient(p), a, a * 1e-5);
      // brute force: the 200 lowest q = (m / lx)^2 + (n / ly)^2
      const int big = 200;
      double* all = new double[big * big];
      int na = 0;
      for(int m = 1; m <= big; ++m)
        for(int n = 1; n <= big; ++n)
          all[na++] = a * ((m / (double)p.width) * (m / (double)p.width)
                           + (n / (double)p.height) * (n / (double)p.height));
      std::sort(all, all + na);
      double worst = 0;
      bool sorted = true;
      for(size_t k = 0; k < modes; ++k){
        worst = max(worst, fabs(bank->getFrequency(k) / all[k] - 1));
        if(k)
          sorted = sorted && bank->getFrequency(k) >= bank->getFrequency(k - 1);
      }
      CHECK(worst < 1e-5);
      CHECK(sorted);
      // the 200th mode is below the 201st: a whole set of the lowest
      CHECK(bank->getFrequency(modes - 1) <= all[modes]);
      // T60 law: t60Low at DC, t60High at highFrequency
      CHECK_CLOSE(ModalResonatorBank::getPlateT60(p, 0), p.t60Low, 1e-4);
      CHECK_CLOSE(ModalResonatorBank::getPlateT60(p, p.highFrequency), p.t60High, 1e-4);
      double t = bank->getT60(modes - 1), fk = bank->getFrequency(modes - 1);
      double s0 = 6.907755 / p.t60Low;
      double s2 = (6.907755 / p.t60High - s0) / (p.highFrequency * p.highFrequency);
      CHECK_CLOSE(t, 6.907755 / (s0 + s2 * fk * fk), 1e-4 * t);
      // a thicker plate: fewer modes in [200, 1000] Hz than the bank holds
      p.thickness = 0.004f;
      p.minFrequency = 200;
      p.maxFrequency = 1000;
      // f_mn scales with the thickness
      int inBand = 0;
      for(int i = 0; i < na; ++i){
        double fi = all[i] * 8;
        inBand += fi >= 200 && fi <= 1000;
      }
      got = bank->setPlate(p);
      CHECK((int)got == inBand);
      if((int)got != inBand)
        debugMessage("plate: found, brute force", (float)got, (float)inBand);
      CHECK(got < modes);
      CHECK(bank->getFrequency(0) >= 200);
      CHECK(bank->getFrequency(got - 1) <= 1000);
      debugMessage("plate: modes in 200-1000 Hz at 4 mm", (float)got);
      // and it renders: bounded, not silent
      float* y = new float[4800];
      impulse(bank, y, 4800);
      double pk = peak(y, 0, 4800);
      CHECK(pk > 1e-4 && pk < 10);
      delete[] y;
      delete[] all;
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("degenerate plates have no modes; the search ends");
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, 64);
      // not a constant -ffast-math may fold
      volatile float infinity = INFINITY;
      const float inf = infinity;
      // each would loop forever, or past an int: no modes instead
      for(int k = 0; k < 8; ++k){
        PlateModel p;
        if(k == 0) p.thickness = 0;
        if(k == 1) p.youngs = 0;
        if(k == 2) p.poisson = 2;
        if(k == 3) p.density = -1;
        if(k == 4) p.width = inf;
        if(k == 5){ p.width = 1e30f; p.height = 1e-30f; } // the orders' range below a float's: (m / lx)^2 is 0
        if(k == 6) p.minFrequency = 1e30f;
        if(k == 7) p.maxFrequency = -1e30f;
        CHECK(bank->setPlate(p) == 0);
      }
      // a T60 of 0 at DC is a short decay, not a lossless plate
      PlateModel p;
      p.t60Low = 0;
      CHECK(bank->setPlate(p) > 0);
      bank->reset();
      float* y = new float[48000];
      impulse(bank, y, 48000);
      CHECK(peak(y, 47000, 48000) < 1e-6);
      delete[] y;
      ModalResonatorBank::destroy(bank);
    }
    {
      TEST("ModalResonatorBank: hot input at extreme settings, finite and bounded");
      // modes at DC, 20 Hz and the top, lossless (T60 0 and 1e30), the longest and the shortest decays
      const float freqs[] = {0, 20, 1000, 0.49f * SR, 1e30f, -1e30f};
      const float t60s[] = {0, 1e30f, 300, 1e-30f, -1e30f};
      const size_t modes = 30;
      ModalResonatorBank* bank = ModalResonatorBank::create(SR, modes);
      for(size_t k = 0; k < modes; ++k)
        bank->setMode(k, freqs[k % 6], t60s[k / 6], 1, 1, -1);
      bank->reset();
      const size_t len = 64, n = 3 * (size_t)SR;
      float x[len], l[len], r[len];
      bool ok = true;
      for(size_t i = 0; i < n; i += len){
        for(size_t j = 0; j < len; ++j)
          x[j] = i < n / 2 ? hotSample(1e6f) : 1e6f; // noise, then DC
        bank->process(x, l, r, len);
        // a lossless mode grows at most linearly: by 1e6 times its output gain 1 / cos(theta / 2) (at most 32
        // here) a sample, 30 modes over 3 s, under 1.4e14
        ok = ok && boundedSamples(l, len, 1.4e14f) && boundedSamples(r, len, 1.4e14f);
      }
      CHECK(ok);
      // each setter at extreme finite values, the rest nominal, under full-scale noise
      const float extremes[] = {1e30f, -1e30f, 0, 1e-30f};
      for(int which = 0; which < 4; ++which){
        for(float v : extremes){
          bank->setModeCount(0);
          bank->setMode(0, 440, 2, 1, 1, 1);
          bank->setMode(1, 3000, 0.5f, 1, 1, 1);
          if(which == 0) bank->setFrequency(0, v);
          if(which == 1) bank->setT60(0, v);
          if(which == 2) bank->setInputGain(0, v);
          if(which == 3) bank->setOutputGains(0, v, v);
          bank->reset();
          bool finite = true;
          for(size_t i = 0; i < SR / 2; i += len){
            for(size_t j = 0; j < len; ++j)
              x[j] = hotSample(1);
            bank->process(x, l, r, len);
            finite = finite && finiteSamples(l, len) && finiteSamples(r, len);
          }
          CHECK(finite);
          if(!finite)
            debugMessage("extreme setter: which, value", (float)which, v);
        }
      }
      // each plate field at extreme finite values
      for(int field = 0; field < 17; ++field){
        for(float v : extremes){
          PlateModel p;
          float* f[] = {&p.width, &p.height, &p.thickness, &p.youngs, &p.density, &p.poisson, &p.t60Low,
                        &p.t60High, &p.highFrequency, &p.inputX, &p.inputY, &p.leftX, &p.leftY, &p.rightX,
                        &p.minFrequency, &p.maxFrequency, &p.gain};
          *f[field] = v;
          bank->setPlate(p);
          bank->reset();
          bool finite = true;
          for(size_t i = 0; i < SR / 8; i += len){
            for(size_t j = 0; j < len; ++j)
              x[j] = hotSample(1);
            bank->process(x, l, r, len);
            finite = finite && finiteSamples(l, len) && finiteSamples(r, len);
          }
          CHECK(finite);
          if(!finite)
            debugMessage("extreme plate: field, value, modes", (float)field, v, (float)bank->getModeCount());
        }
      }
      ModalResonatorBank::destroy(bank);
    }
  }
};
