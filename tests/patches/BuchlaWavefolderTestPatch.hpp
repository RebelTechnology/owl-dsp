#include <memory>
#include "TestPatch.hpp"
#include "BuchlaWavefolder.h"
#include <algorithm>

/*
 * Unit test for BuchlaWavefolder.h: the static fold curve against the circuit's
 * map from Table 1's resistors (folds, peaks, slopes) and near the paper's
 * printed cell equations; odd symmetry, exact, and no even harmonics; DC
 * giving the static curve, through the tone pole at unity; the ADAA mean
 * against a double-precision integral over random segments of every length
 * and across the thresholds; the second-order value against a piecewise
 * Simpson integral of the hat density, coincident points included; the
 * tone pole's response, -3 dB at 1 / (2 pi RF2 C); drive, the per-sample
 * drive call, the block call and reset at both orders, at the rate and
 * oversampled; bounds; ADAA lowering the aliasing of a driven 4.99 kHz
 * sine against the naive fold, order 2 further than order 1; and the
 * oversampled path: its latency on a ramp, its passband and its aliasing
 * against the rate's.
 */
class BuchlaWavefolderTestPatch : public TestPatch {
public:
  // the printed equations, as printed: each cell slope Vin - offset sgn(Vin)
  // over its threshold, 0 under it
  static double printed(double v){
    const double t[5] = {0.6, 2.994, 5.46, 1.8, 4.08};
    const double a[5] = {0.8333, 0.3768, 0.2829, 0.5743, 0.2673};
    const double b[5] = {0.5, 1.1281, 1.5446, 1.0338, 1.0907};
    const double c[5] = {-12.000, -27.777, -21.428, 17.647, 36.363};
    double s = v < 0 ? -1 : 1, y = 5.000 * v;
    for(int k = 0; k < 5; ++k)
      if(fabs(v) > t[k])
        y += c[k] * (a[k] * v - b[k] * s);
    return y;
  }

  // cell k's gain past its threshold, in double, from Table 1: its op-amp
  // at the 6 V rail leaves its - input at (Vin / R1 - 6 sgn(Vin) / R2) / G,
  // which drives R3 into a summer and RF2 (1.2M) to the output
  static double cellGain(int k){
    const double r1[5] = {10e3, 49.9e3, 91e3, 30e3, 68e3};
    const double r3[5] = {100e3, 43.2e3, 56e3, 68e3, 33e3};
    const double r2 = 100e3, rf2 = 1.2e6;
    return (k < 3 ? -1 : 1) * rf2 / (r1[k] * r3[k] * (1 / r1[k] + 1 / r2 + 1 / r3[k]));
  }

  static double threshold(int k){
    const double r1[5] = {10e3, 49.9e3, 91e3, 30e3, 68e3};
    return 6 * r1[k] / 100e3;
  }

  // the circuit's map in double: each cell its gain times (Vin - threshold sgn(Vin))
  static double model(double v){
    double y = 5.0 * v;
    for(int k = 0; k < 5; ++k){
      double t = threshold(k);
      if(fabs(v) > t)
        y += cellGain(k) * (v - (v < 0 ? -t : t));
    }
    return y;
  }

  // its antiderivative, 0 at 0
  static double integral(double v){
    double y = 2.5 * v * v;
    for(int k = 0; k < 5; ++k){
      double t = threshold(k), u = fabs(v);
      if(u > t)
        y += cellGain(k) * 0.5 * (u - t) * (u - t);
    }
    return y;
  }

  static double exactMean(float a, float b){
    double d = (double)a - b;
    if(fabs(d) < 1e-12)
      return model(a);
    return (integral(a) - integral(b)) / d;
  }

  // the fold under the triangular density on a, b, c, in double: Simpson's
  // rule, exact for the quadratic pieces between the points and thresholds
  static double exactMean2(float a, float b, float c){
    double p[3] = {a, b, c};
    std::sort(p, p + 3);
    double lo = p[0], mid = p[1], hi = p[2];
    if(hi == lo)
      return model(lo);
    double knots[13];
    int n = 0;
    knots[n++] = lo;
    knots[n++] = mid;
    knots[n++] = hi;
    for(int k = 0; k < 5; ++k)
      for(double t : {(double)BuchlaWavefolder::T[k], -(double)BuchlaWavefolder::T[k]})
        if(t > lo && t < hi)
          knots[n++] = t;
    std::sort(knots, knots + n);
    auto density = [=](double t){
      return t < mid || hi == mid ? 2 * (t - lo) / ((hi - lo) * (mid - lo)) : 2 * (hi - t) / ((hi - lo) * (hi - mid));
    };
    auto g = [&](double t){ return model(t) * density(t); };
    double sum = 0;
    for(int i = 0; i + 1 < n; ++i){
      double u = knots[i], v = knots[i + 1];
      if(v > u)
        sum += (v - u) / 6 * (g(u) + 4 * g(0.5 * (u + v)) + g(v));
    }
    return sum;
  }

  struct Lcg {
    uint32_t s = 12345;
    float next(){ // [0, 1)
      s = s * 1664525u + 1013904223u;
      return (s >> 8) * (1.0f / 16777216.0f);
    }
  };

  // power of harmonic m of a whole number of CYCLES periods in y[N]
  static double harmonic(const float* y, int N, int cycles, int m){
    double re = 0, im = 0;
    for(int n = 0; n < N; ++n){
      double ph = 2 * M_PI * (double)((long)cycles * m * n % N) / N;
      re += y[n] * cos(ph);
      im += y[n] * sin(ph);
    }
    return 2 * (re * re + im * im) / N;
  }

  // aliased energy over harmonic energy (dB) of a sine of CYCLES periods in
  // 4800 samples at unit amplitude
  static double aliasDb(BuchlaWavefolder& g, const int CYCLES = 499){
    const int N = 4800;
    std::unique_ptr<float[]> yOwner(new float[N]());
    float* y = yOwner.get();
    g.reset();
    for(int n = 0; n < N; ++n)
      g.process((float)sin(2 * M_PI * CYCLES * n / (double)N));
    for(int n = 0; n < N; ++n)
      y[n] = g.process((float)sin(2 * M_PI * CYCLES * n / (double)N));
    double total = 0, mean = 0;
    for(int n = 0; n < N; ++n)
      mean += y[n];
    mean /= N;
    for(int n = 0; n < N; ++n)
      total += (y[n] - mean) * (y[n] - mean);
    double h = 0;
    for(int m = 1; CYCLES * m < N / 2; ++m)
      h += harmonic(y, N, CYCLES, m);
    return 10 * log10(std::max<double>(total - h, 1e-30) / h);
  }

  BuchlaWavefolderTestPatch(){
    BuchlaWavefolder* fp = BuchlaWavefolder::create(48000.0f);
    BuchlaWavefolder& f = *fp;
    // the defaults, then order 1 at the rate as the tests' base state
    CHECK_EQUAL(f.getOrder(), 2);
    CHECK_EQUAL(f.getOversample(), 2);
    CHECK_EQUAL(f.getLatency(), 2 * BuchlaWavefolder::HB_TAPS - 1.0f);
    f.setOrder(1);
    f.setOversample(1);
    CHECK_EQUAL(f.getLatency(), 0.5f);
    {
      TEST("static fold against the circuit");
      float worstPrinted = 0, worstModel = 0;
      for(float v = -12; v <= 12; v += 0.0007f){
        worstPrinted = std::max(worstPrinted, fabsf(BuchlaWavefolder::fold(v) - (float)printed(v)));
        worstModel = std::max(worstModel, fabsf(BuchlaWavefolder::fold(v) - (float)model(v)));
      }
      debugMessage("fold error printed/circuit", worstPrinted, worstModel);
      // the printed coefficients are the circuit's rounded to four or five
      // digits: 23 mV apart at 12 V
      CHECK(worstPrinted < 2.5e-2f);
      // float rounding of terms up to about 80
      CHECK(worstModel < 2e-5f);
      for(int k = 0; k < 5; ++k){
        CHECK_CLOSE(BuchlaWavefolder::T[k], (float)threshold(k), 1e-7f);
        CHECK_CLOSE(BuchlaWavefolder::W[k], (float)cellGain(k), 1e-6f);
      }
      CHECK_CLOSE(BuchlaWavefolder::TONE_HZ, 1326.2912f, 1e-3f);
      // folds and peaks
      const float folds[5] = {0.6f, 1.8f, 2.994f, 4.08f, 5.46f};
      const float peaks[5] = {3.0f, -3.0f, 3.131351f, -2.657986f, 3.400822f};
      for(int k = 0; k < 5; ++k)
        CHECK_CLOSE(BuchlaWavefolder::fold(folds[k]), peaks[k], 2e-5f);
      CHECK_CLOSE(BuchlaWavefolder::SLOPE, -1.6713903f, 1e-5f);
      CHECK_CLOSE(BuchlaWavefolder::fold(1e-3f) / 1e-3f, 5.0f, 1e-3f);
      CHECK_CLOSE((BuchlaWavefolder::fold(11.0f) - BuchlaWavefolder::fold(10.0f)), BuchlaWavefolder::SLOPE, 1e-4f);
      CHECK_EQUAL(BuchlaWavefolder::fold(0.0f), 0.0f);
      // the slopes between folds alternate: -5, 5.13, -5.33, 4.39
      CHECK_CLOSE((BuchlaWavefolder::fold(1.5f) - BuchlaWavefolder::fold(1.0f)) / 0.5f, -5.0f, 1e-3f);
      CHECK_CLOSE((BuchlaWavefolder::fold(2.5f) - BuchlaWavefolder::fold(2.0f)) / 0.5f, 5.135f, 1e-2f);
      // shape is the fold at the drive, over 5
      f.setDrive(3.0f);
      CHECK_EQUAL(f.getDrive(), 3.0f);
      CHECK_CLOSE(f.shape(0.2f), 0.2f * BuchlaWavefolder::fold(0.6f), 1e-6f);
      f.setDrive(1.0f);
    }
    {
      TEST("symmetry");
      bool odd = true, oddMean = true;
      Lcg r;
      for(int i = 0; i < 100000; ++i){
        float a = 24 * r.next() - 12, b = a + (r.next() - 0.5f) * (i & 1 ? 0.01f : 8.0f);
        // exact by the order of the sums, which -ffast-math may change: there within a bit of the terms (up to 80)
        float y = BuchlaWavefolder::fold(a), ny = BuchlaWavefolder::fold(-a);
        float m = BuchlaWavefolder::foldMean(a, b), nm = BuchlaWavefolder::foldMean(-a, -b);
        odd = odd && (ny == -y || fastMathClose(ny, -y, 1e-5f));
        oddMean = oddMean && (nm == -m || fastMathClose(nm, -m, 1e-5f));
      }
      CHECK(odd);
      CHECK(oddMean);
      // a sine through it, ADAA on (both orders) and the tone pole too, has
      // no even harmonics and no DC
      const int N = 4800, CYCLES = 10;
      std::unique_ptr<float[]> yOwner(new float[N]());
      float* y = yOwner.get();
      for(int order = 1; order <= 2; ++order){
        f.setOrder(order);
        f.setDrive(6.0f);
        f.reset();
        for(int n = 0; n < N; ++n)
          f.process((float)sin(2 * M_PI * CYCLES * n / (double)N));
        double dc = 0;
        for(int n = 0; n < N; ++n){
          y[n] = f.process((float)sin(2 * M_PI * CYCLES * n / (double)N));
          dc += y[n];
        }
        dc /= N;
        double h1 = harmonic(y, N, CYCLES, 1), even = 0, odds = 0;
        for(int m = 2; m <= 20; ++m)
          (m % 2 ? odds : even) += harmonic(y, N, CYCLES, m);
        debugMessage("dc, even/fundamental dB, odd/fundamental dB", (float)dc,
                     (float)(10 * log10(even / h1 + 1e-30)), (float)(10 * log10(odds / h1)));
        CHECK(fabs(dc) < 1e-5);
        CHECK(10 * log10(even / h1 + 1e-30) < -100);
        CHECK(10 * log10(odds / h1) > -20);
      }
      f.setOrder(1);
      f.setDrive(1.0f);
    }
    {
      TEST("DC gives the static curve");
      const float levels[] = {-1.0f, -0.4f, 0.0f, 0.1f, 0.33f, 0.9f};
      for(int order = 1; order <= 2; ++order){
        f.setOrder(order);
        for(int tone = 0; tone < 2; ++tone){
          f.setTone(tone);
          CHECK_EQUAL(f.getTone(), (bool)tone);
          f.setDrive(7.0f);
          for(float c : levels){
            f.reset();
            float y = 0;
            for(int n = 0; n < 2000; ++n)
              y = f.process(c);
            if(tone || order == 2)
              CHECK_CLOSE(y, f.shape(c), 1e-5f);
            else
              CHECK_EQUAL(y, f.shape(c));
          }
        }
      }
      f.setOrder(1);
      f.setTone(true);
      f.setDrive(1.0f);
    }
    {
      TEST("mean against the exact integral");
      Lcg r;
      float worst = 0;
      for(int i = 0; i < 300000; ++i){
        // centres over +-12 V, steps from 1e-6 to 10 V, both signs
        float a = 24 * r.next() - 12;
        float d = powf(10.0f, -6 + 7 * r.next()) * (r.next() < 0.5f ? -1 : 1);
        float b = a - d;
        worst = std::max(worst, fabsf(BuchlaWavefolder::foldMean(a, b) - (float)exactMean(a, b)));
      }
      debugMessage("mean error", worst);
      CHECK(worst < 5e-5f);
      // a zero step is the curve; short steps across every threshold are
      // exact, where a midpoint would be off by the change of slope / 8
      bool same = true;
      for(float v = -12; v <= 12; v += 0.013f)
        same = same && BuchlaWavefolder::foldMean(v, v) == BuchlaWavefolder::fold(v);
      CHECK(same);
      const float steps[] = {1e-6f, 1e-4f, 1e-2f};
      for(int k = 0; k < 5; ++k){
        for(float d : steps){
          for(float s : {1.0f, -1.0f}){
            float a = s * BuchlaWavefolder::T[k] + 0.3f * d, b = s * BuchlaWavefolder::T[k] - 0.7f * d;
            CHECK_CLOSE(BuchlaWavefolder::foldMean(a, b), (float)exactMean(a, b), 3e-5f);
          }
        }
      }
    }
    {
      TEST("second-order mean against the exact integral");
      Lcg r;
      float worst = 0, worstShort = 0;
      bool odd = true;
      for(int i = 0; i < 200000; ++i){
        // centres over +-12 V, spacings from 1e-6 to 10 V, a third of them
        // with two points coincident (a turning point, or a held input)
        float a = 24 * r.next() - 12;
        float s1 = powf(10.0f, -6 + 7 * r.next()) * (r.next() < 0.5f ? -1 : 1);
        float s2 = powf(10.0f, -6 + 7 * r.next()) * (r.next() < 0.5f ? -1 : 1);
        float b = a - s1, c = b - s2;
        int kind = i % 3;
        if(kind == 1)
          c = b;
        else if(kind == 2)
          c = a;
        float e = fabsf(BuchlaWavefolder::foldMean2(a, b, c) - (float)exactMean2(a, b, c));
        worst = std::max(worst, e);
        if(fabsf(s1) < 1e-3f && fabsf(s2) < 1e-3f)
          worstShort = std::max(worstShort, e);
        // exact as fold()'s; under -ffast-math within two bits of the terms (GCC: 1.3e-5)
        float m = BuchlaWavefolder::foldMean2(a, b, c), nm = BuchlaWavefolder::foldMean2(-a, -b, -c);
        odd = odd && (nm == -m || fastMathClose(nm, -m, 3e-5f));
      }
      debugMessage("second-order mean error, all and short", worst, worstShort);
      CHECK(worst < 5e-5f);
      CHECK(worstShort < 5e-5f);
      CHECK(odd);
      // three equal points are the curve; in the linear region, 5 times
      // the mean of the three
      float same = 0;
      for(float v = -12; v <= 12; v += 0.013f)
        same = std::max(same, fabsf(BuchlaWavefolder::foldMean2(v, v, v) - BuchlaWavefolder::fold(v)));
      CHECK(same < 2e-5f);
      CHECK_CLOSE(BuchlaWavefolder::foldMean2(0.1f, -0.3f, 0.5f), 5.0f * 0.1f, 1e-6f);
      // points straddling each threshold, closely spaced
      const float steps[] = {1e-6f, 1e-4f, 1e-2f};
      for(int k = 0; k < 5; ++k){
        for(float d : steps){
          for(float s : {1.0f, -1.0f}){
            float a = s * BuchlaWavefolder::T[k] + 0.3f * d, b = s * BuchlaWavefolder::T[k] - 0.7f * d;
            float c = s * BuchlaWavefolder::T[k] + 0.9f * d;
            CHECK_CLOSE(BuchlaWavefolder::foldMean2(a, b, c), (float)exactMean2(a, b, c), 3e-5f);
          }
        }
      }
      CHECK_EQUAL(f.getOrder(), 1);
      f.setOrder(2);
      CHECK_EQUAL(f.getOrder(), 2);
      f.setOrder(3);
      CHECK_EQUAL(f.getOrder(), 1);
    }
    {
      TEST("tone pole");
      // small signal, the plain fold at unity gain: the pole alone
      f.setAntialiasing(false);
      CHECK_EQUAL(f.getAntialiasing(), false);
      f.setDrive(0.05f);
      const int N = 4800;
      std::unique_ptr<float[]> yOwner(new float[N]());
      float* y = yOwner.get();
      const int cyc[3] = {10, 133, 1000}; // 100 Hz, 1.33 kHz, 10 kHz
      double gains[3];
      for(int j = 0; j < 3; ++j){
        f.reset();
        for(int n = 0; n < N; ++n)
          f.process((float)sin(2 * M_PI * cyc[j] * n / (double)N));
        for(int n = 0; n < N; ++n)
          y[n] = f.process((float)sin(2 * M_PI * cyc[j] * n / (double)N));
        // the drive's 0.05 V is 0.05 out at unity
        gains[j] = 10 * log10(harmonic(y, N, cyc[j], 1) / (0.05 * 0.05 * N / 2.0));
      }
      debugMessage("tone dB at 100, 1330, 10000 Hz", (float)gains[0], (float)gains[1], (float)gains[2]);
      // the TPT pole is the bilinear transform prewarped at the corner
      for(int j = 0; j < 3; ++j){
        double r = tan(M_PI * cyc[j] * 10 / 48000.0) / tan(M_PI * 1326.2912 / 48000.0);
        CHECK(fabs(gains[j] + 10 * log10(1 + r * r)) < 0.02);
      }
      CHECK(gains[1] < -3.0103);
      // it has a zero at Nyquist: below the analog pole's -17.6 dB
      CHECK(gains[2] < -17.6);
      CHECK(gains[2] > -19.5);
      f.setAntialiasing(true);
      f.setDrive(1.0f);
    }
    {
      TEST("drive, block call and reset");
      Lcg r;
      float in[257], out[257], drive[257], ref[257];
      for(int i = 0; i < 257; ++i){
        in[i] = (r.next() - 0.5f) * (i < 128 ? 0.002f : 2.0f) + (i < 128 ? 0.3f : 0.0f);
        drive[i] = 0.5f + 9.5f * r.next();
      }
      for(int on = 0; on < 6; ++on){
        f.setOversample(on < 3 ? 1 : 2);
        f.setAntialiasing(on % 3);
        f.setOrder(on % 3 == 2 ? 2 : 1);
        for(int tone = 0; tone < 2; ++tone){
          f.setTone(tone);
          f.setDrive(4.0f);
          f.reset();
          f.process(in, out, 100);
          f.process(in + 100, out + 100, 157);
          f.reset();
          bool same = true;
          for(int i = 0; i < 257; ++i)
            same = same && f.process(in[i]) == out[i];
          CHECK(same);
          // the per-sample drive, against setDrive sample by sample
          f.reset();
          f.process(in, out, drive, 257);
          CHECK_EQUAL(f.getDrive(), 4.0f);
          f.reset();
          for(int i = 0; i < 257; ++i){
            f.setDrive(drive[i]);
            ref[i] = f.process(in[i]);
          }
          same = true;
          for(int i = 0; i < 257; ++i)
            same = same && ref[i] == out[i];
          CHECK(same);
          if(on == 0 && !tone){
            bool plain = true;
            for(int i = 0; i < 257; ++i)
              plain = plain && out[i] == 0.2f * BuchlaWavefolder::fold(drive[i] * in[i]);
            CHECK(plain);
          }
        }
      }
      f.setAntialiasing(true);
      f.setTone(false);
      f.setDrive(1.0f);
      for(int on = 0; on < 4; ++on){
        f.setOversample(on < 2 ? 1 : 2);
        f.setOrder(on % 2 + 1);
        f.process(5.0f);
        f.process(-3.0f);
        f.reset();
        CHECK_EQUAL(f.process(0.0f), 0.0f);
      }
      f.setOversample(1);
      f.setOrder(1);
      f.setTone(true);
    }
    {
      TEST("bounded");
      Lcg r;
      for(int on = 0; on < 6; ++on){
        f.setOversample(on < 3 ? 1 : 2);
        f.setAntialiasing(on % 3);
        f.setOrder(on % 3 == 2 ? 2 : 1);
        f.setTone(false);
        f.setDrive(10.4f);
        f.reset();
        float peak = 0;
        bool finite = true;
        for(int n = 0; n < 48000; ++n){
          float y = f.process((r.next() - 0.5f) * 2.0f);
          peak = std::max(peak, fabsf(y));
          finite = finite && finiteSample(y);
        }
        debugMessage("peak at drive 10.4", peak);
        CHECK(finite);
        // oversampled, the interpolated noise overshoots its samples, the
        // fold past 10.4 V leaves +-1, and the decimator rings on the plain
        // fold's edges
        CHECK(peak <= (on < 3 ? 1.0f : 3.0f));
      }
      f.setOversample(1);
      f.setTone(true);
      f.setAntialiasing(true);
      f.setOrder(1);
      f.setDrive(1.0f);
    }
    {
      TEST("ADAA lowers aliasing");
      f.setTone(false);
      const float drives[3] = {2.0f, 5.0f, 10.0f};
      for(float d : drives){
        f.setDrive(d);
        f.setAntialiasing(true);
        double on = aliasDb(f);
        f.setOrder(2);
        double on2 = aliasDb(f);
        f.setOrder(1);
        f.setAntialiasing(false);
        double off = aliasDb(f);
        debugMessage("alias dB adaa/naive at drive", d, (float)on, (float)off);
        debugMessage("alias dB adaa2 at drive", d, (float)on2);
        CHECK(on < off - 4);
        CHECK(on2 < off - 4);
        // at the sample rate the top harmonics order 2's kernel lowers are
        // much of the signal, so it gains least at the deepest fold
        if(d < 10)
          CHECK(on2 < on - 4);
      }
      // at twice the rate, as a synth voice runs it: 2.8 kHz, 8.6 V
      BuchlaWavefolder* g = BuchlaWavefolder::create(96000.0f);
      g->setOversample(1);
      g->setOrder(1);
      g->setTone(false);
      g->setDrive(8.6f);
      double on = aliasDb(*g, 140);
      g->setOrder(2);
      double on2 = aliasDb(*g, 140);
      debugMessage("alias dB at 96 kHz, 2.8 kHz, 8.6 V: adaa, adaa2", (float)on, (float)on2);
      CHECK(on2 < on - 4);
      BuchlaWavefolder::destroy(g);
      f.setAntialiasing(true);
      f.setTone(true);
    }
    {
      TEST("oversampled");
      CHECK_EQUAL(f.getOversample(), 1);
      f.setOversample(3);
      CHECK_EQUAL(f.getOversample(), 1);
      f.setOversample(2);
      CHECK_EQUAL(f.getOversample(), 2);
      // a ramp in the linear region comes out as the ramp, getLatency() late:
      // the halfbands are linear phase with unity DC gain, and each ADAA
      // order's mean of a line is the line at its delay
      f.setTone(false);
      f.setDrive(0.5f);
      const int N = 4800;
      for(int mode = 0; mode < 3; ++mode){
        f.setAntialiasing(mode > 0);
        f.setOrder(mode == 2 ? 2 : 1);
        f.reset();
        float L = f.getLatency(), worst = 0;
        for(int n = 0; n < N; ++n){
          float y = f.process(-1 + 2.0f * n / N);
          if(n > 100)
            worst = std::max(worst, fabsf(y - 0.5f * (-1 + 2.0f * (n - L) / N)));
        }
        debugMessage("oversampled ramp error, latency", worst, L);
        CHECK(worst < 2e-6f);
      }
      CHECK_EQUAL(f.getLatency(), 2 * BuchlaWavefolder::HB_TAPS - 1.0f);
      // the passband: 10 and 20 kHz through the plain fold, small signal
      f.setAntialiasing(false);
      f.setDrive(0.05f);
      std::unique_ptr<float[]> yOwner(new float[N]());
      float* y = yOwner.get();
      const int cyc[2] = {1000, 2000};
      double gains[2];
      for(int j = 0; j < 2; ++j){
        f.reset();
        for(int n = 0; n < N; ++n)
          f.process((float)sin(2 * M_PI * cyc[j] * n / (double)N));
        for(int n = 0; n < N; ++n)
          y[n] = f.process((float)sin(2 * M_PI * cyc[j] * n / (double)N));
        gains[j] = 10 * log10(harmonic(y, N, cyc[j], 1) / (0.05 * 0.05 * N / 2.0));
      }
      debugMessage("oversampled passband dB at 10, 20 kHz", (float)gains[0], (float)gains[1]);
      CHECK(fabs(gains[0]) < 0.01);
      CHECK(gains[1] < 0 && gains[1] > -0.3);
      // full drive, 1.76 kHz: ADAA2 at twice the rate against the rate's
      f.setAntialiasing(true);
      f.setOrder(2);
      f.setDrive(10.0f);
      double os2 = aliasDb(f, 176);
      f.setOversample(1);
      double os1 = aliasDb(f, 176);
      debugMessage("alias dB at 1.76 kHz, 10 V, ADAA2: oversampled, at the rate", (float)os2, (float)os1);
      CHECK(os2 < os1 - 15);
      f.setOrder(1);
      f.setTone(true);
      f.setDrive(1.0f);
    }
    BuchlaWavefolder::destroy(fp);
    {
      TEST("BuchlaWavefolder: hot input at extreme settings, finite and bounded");
      // past the last fold the circuit's map is linear (slope SLOPE, -1.67 V/V), so the output follows the
      // input's level: within 4 MAX_VOLTS (the gain 0.2 times the slope, with the halfbands' overshoot and ADAA's
      // means far inside that) for input up to +-1e6 at drives up to MAX_DRIVE
      float in[64], out[64];
      for(int mode = 0; mode < 6; ++mode){
        for(float d : {1.0f, 100.0f, BuchlaWavefolder::MAX_DRIVE}){
          BuchlaWavefolder g(48000.0f);
          g.setOversample(mode < 3 ? 1 : 2);
          g.setAntialiasing(mode % 3);
          g.setOrder(mode % 3 == 2 ? 2 : 1);
          g.setTone(d == 1.0f);
          g.setDrive(d);
          // the longest run at the most expensive setting
          int blocks = mode == 5 && d == 100.0f ? 2 * 48000 / 64 : 48000 / 4 / 64;
          bool bounded = true;
          for(int b = 0; b < blocks; ++b){
            for(int i = 0; i < 64; ++i)
              in[i] = (b & 8) ? (i & 32 ? 1e6f : -1e6f) : hotSample(b & 4 ? 1e6f : 1e3f);
            g.process(in, out, 64);
            bounded = bounded && boundedSamples(out, 64, 4 * BuchlaWavefolder::MAX_VOLTS);
          }
          CHECK(bounded);
        }
      }
      // extreme finite drives, held to MAX_DRIVE, in blocks, per sample and per sample in the block call
      float drive[64];
      for(float v : {1e30f, -1e30f, 0.0f, 1e-30f}){
        for(int over = 1; over <= 2; ++over){
          BuchlaWavefolder g(48000.0f);
          g.setOversample(over);
          g.setDrive(v);
          bool finite = true;
          for(int b = 0; b < 30; ++b){
            for(int i = 0; i < 64; ++i){
              in[i] = hotSample(1e6f);
              drive[i] = g.getDrive();
            }
            if(b < 10){
              g.process(in, out, 64);
            }else if(b < 20){
              for(int i = 0; i < 64; ++i)
                out[i] = g.process(in[i]);
            }else{
              g.process(in, out, drive, 64);
            }
            finite = finite && boundedSamples(out, 64, 4 * BuchlaWavefolder::MAX_VOLTS);
          }
          CHECK(finite);
        }
      }
    }
  }
};
