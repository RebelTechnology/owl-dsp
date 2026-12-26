#include "TestPatch.hpp"
#include "BBDLine.h"
#include "RandomLFO.h"

/*
 * Unit test for BBDLine.h: unity at DC through every filter order; the
 * delay is N / (2 f_clk) plus the two Butterworth filters' group delay
 * (the impulse response's centroid); a steady sine comes out at
 * |sinc(f / f_clk)| / (1 + (f / f_c)^2K) of its level; the cutoff tracks
 * the clock up to its cap, or stays fixed; a clock step is continuous and
 * scales the pitch by the clock ratio for one transit; a random clock stays
 * bounded; a long run keeps its level (the event recursion is resynced);
 * blocks match samples; the compander is near unity on a steady sine,
 * pushes the bucket noise down in silence, passes an isolated burst's
 * echo at the steady-state gain and lets a burst recirculated at loop gain
 * 0.7 decay below -100 dBFS; the leak is e^(-delay / tau);
 * fewer stages shorten the delay; reset silences the line. The fixed c11
 * filters: unity at DC, the circuit's pair re 1 kHz (+0.77 dB at 2 kHz,
 * -6.5 at 4 kHz) at 80, 150 and 300 ms, the image at 10 kHz of a sine at
 * f_clk - 10 kHz at |H_in| |sinc| |H_out| and under the tracking filters';
 * blocks match samples, switching stays bounded. The compander reference:
 * the compressed level sqrt(REF avg|u|), the round trip's gain unchanged,
 * the noise under a sine down by 10 log10 of the REFs' ratio, and with
 * the fixed filters a burst's echo at the steady-state gain. The c11
 * couplings: off by default; the line's two high-passes at 8 Hz, none at
 * 1 kHz, a DC step dying away; with the compander the steady round trip
 * and the compressed level unchanged, a DC step held; blocks match
 * samples, a random clock over bursts and switching stay bounded; reset
 * silences them too. The fixed filter scale: 1 by default, clamped; unity
 * at DC and the c11 response at f / k for k 0.5 and 1.5; kept, and without
 * effect, while the tracking filters are on; swept every block, blocks
 * match samples and a sine's output has no steps.
 */
class BBDLineTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;

  // the expected DC group delay, samples: the FIFO's and two Butterworths'
  static double expectedDelay(const BBDLine& b, int order){
    double wc = 2 * M_PI * b.getCutoff();
    return (b.getDelay() + 2 / (wc * sin(M_PI / (2 * order)))) * SR;
  }

  // centroid of the impulse response over len samples, and its sum
  static void impulse(BBDLine& b, int len, double& centroid, double& sum){
    b.reset();
    double m = 0;
    sum = 0;
    for(int n = 0; n < len; ++n){
      double y = b.process(n == 0 ? 1.0f : 0.0f);
      m += n * y;
      sum += y;
    }
    centroid = m / sum;
  }

  // the DFT amplitude at freq (a whole number of periods in len) of the
  // output for a sine of amplitude amp, after settle samples
  static double sineGain(BBDLine& b, float freq, float amp, int settle, int len){
    b.reset();
    double re = 0, im = 0;
    for(int n = 0; n < settle + len; ++n){
      double ph = 2 * M_PI * freq * n / SR;
      float y = b.process(amp * (float)sin(ph));
      if(n >= settle){
        re += y * cos(ph);
        im += y * sin(ph);
      }
    }
    return 2 * sqrt(re * re + im * im) / len / amp;
  }

  // a Hann-windowed sine burst of len samples from n = 0
  static float burst(int n, float freq, float amp, int len){
    if(n >= len)
      return 0;
    double w = 0.5 - 0.5 * cos(2 * M_PI * n / len);
    return amp * (float)(w * sin(2 * M_PI * freq * n / SR));
  }

  static double analytic(const BBDLine& b, double f, int order){
    double x = M_PI * f / b.getClock();
    double sinc = x == 0 ? 1 : sin(x) / x;
    return fabs(sinc) / (1 + pow(f / b.getCutoff(), 2 * order));
  }

  static double sinc(double f, double clock){
    double x = M_PI * f / clock;
    return x == 0 ? 1 : fabs(sin(x) / x);
  }

  // |H(f)| of a unity-DC all-pole low-pass: a real pole and pairs, kHz
  static double allPole(double f, double real, const double (*pairs)[2], int n){
    double w = f / 1000, g = real * real / (real * real + w * w);
    for(int k = 0; k < n; ++k){
      double a = pairs[k][0], b = pairs[k][1];
      double m0 = a * a + b * b;
      double m1 = sqrt(a * a + (w - b) * (w - b)) * sqrt(a * a + (w + b) * (w + b));
      g *= (m0 / m1) * (m0 / m1);
    }
    return sqrt(g);
  }

  // the c11 circuit's anti-alias and reconstruction filters, in double, from
  // their poles
  static double c11In(double f){
    static const double p[1][2] = {{-1.80590089, 3.16940268}};
    return allPole(f, -4.86778257, p, 1);
  }
  static double c11Out(double f){
    static const double p[2][2] = {{-3.02915443, 2.14622430}, {-1.16740344, 3.49529526}};
    return allPole(f, -7.56920026, p, 2);
  }

  // the line's level at fout (dB) for a sine at fin, after settle samples:
  // a Hann-windowed DFT, so a louder tone at fin does not leak into fout
  static double toneDb(BBDLine& b, double fin, double fout, int settle){
    b.reset();
    const int len = 4800;
    double re = 0, im = 0, sw = 0;
    for(int n = 0; n < settle + len; ++n){
      float y = b.process(0.25f * (float)sin(2 * M_PI * fin * n / SR));
      if(n >= settle){
        double w = 0.5 - 0.5 * cos(2 * M_PI * (n - settle) / len);
        re += w * y * cos(2 * M_PI * fout * n / SR);
        im += w * y * sin(2 * M_PI * fout * n / SR);
        sw += w;
      }
    }
    return 20 * log10(2 * sqrt(re * re + im * im) / sw / 0.25);
  }

  BBDLineTestPatch(){
    {
      TEST("a line whose 100 ms clock is the sample rate starts with its filters set");
      // 9600 stages at 48 kHz (8820 at 44.1 kHz): the first setDelay(0.1f) asks for a clock of fs
      const float rates[] = {48000.0f, 44100.0f};
      const size_t stages[] = {9600, 8820};
      for(int k = 0; k < 2; ++k){
        BBDLine* b = BBDLine::create(rates[k], stages[k]);
        CHECK_EQUAL(b->getClock(), rates[k]);
        CHECK(b->getCutoff() > 0);
        float y = 0;
        for(int i = 0; i < 64; ++i)
          y = b->process(1.0f);
        CHECK(finiteSample(y));
        BBDLine::destroy(b);
      }
    }
    {
      TEST("unity at DC, every order");
      for(int order = 1; order <= BBDLine::MAX_ORDER; ++order){
        BBDLine* b = BBDLine::create(SR, 4096, order);
        b->setDelay(0.1f);
        // the mean: the model's own aliasing (the input an impulse train to
        // H_in) leaves a ripple at the clock's beat, and at orders 1 and 2,
        // whose filters pass much of the audio Nyquist, an error in the mean
        double mean = 0;
        for(int n = 0; n < 14400; ++n){
          float y = b->process(1.0f);
          if(n >= 9600)
            mean += y;
        }
        CHECK_CLOSE(mean / 4800, 1.0, order == 1 ? 0.05 : order == 2 ? 0.005 : 1e-3);
        BBDLine::destroy(b);
      }
    }
    {
      TEST("clock, delay and cutoff");
      BBDLine* b = BBDLine::create(SR);
      CHECK_EQUAL(b->getStages(), 4096);
      b->setDelay(0.3f);
      CHECK_CLOSE(b->getClock(), 2048 / 0.3f, 0.01f);
      CHECK_CLOSE(b->getDelay(), 0.3f, 1e-6f);
      CHECK_CLOSE(b->getCutoff(), b->getClock() / 3, 0.01f);
      // capped at fs/4
      b->setDelay(0.02f);
      CHECK_CLOSE(b->getCutoff(), SR / 4, 0.01f);
      // clamped
      b->setClock(10.0f);
      CHECK_EQUAL(b->getClock(), BBDLine::MIN_CLOCK);
      b->setClock(1e7f);
      CHECK_EQUAL(b->getClock(), BBDLine::MAX_CLOCK);
      // fixed cutoff
      b->setTracking(0, 5000);
      b->setDelay(0.3f);
      CHECK_CLOSE(b->getCutoff(), 5000.0f, 0.01f);
      b->setDelay(0.05f);
      CHECK_CLOSE(b->getCutoff(), 5000.0f, 0.01f);
      // a ratio again, a lower cap
      b->setTracking(0.25f, 8000);
      CHECK_CLOSE(b->getCutoff(), 8000.0f, 0.01f);
      b->setDelay(0.3f);
      CHECK_CLOSE(b->getCutoff(), b->getClock() / 4, 0.01f);
      BBDLine::destroy(b);
    }
    {
      TEST("delay, N / (2 f_clk) plus the filters");
      const float delays[] = {0.3f, 0.1f, 0.02f, 0.0123f};
      for(int order : {5, 3}){
        BBDLine* b = BBDLine::create(SR, 4096, order);
        for(float d : delays){
          b->setDelay(d);
          double centroid, sum;
          impulse(*b, (int)(d * SR) + 4000, centroid, sum);
          CHECK_CLOSE(sum, 1.0, order == 5 ? 0.01 : 0.1);
          CHECK_CLOSE(centroid, expectedDelay(*b, order), 0.25);
        }
        BBDLine::destroy(b);
      }
    }
    {
      TEST("steady sine response");
      BBDLine* b = BBDLine::create(SR);
      struct { float delay, freq; } cases[] = {
        {0.3f, 500}, {0.3f, 1500}, {0.3f, 2000}, {0.1f, 1000}, {0.1f, 5000}, {0.02f, 3000}, {0.02f, 10000},
      };
      for(auto c : cases){
        b->setDelay(c.delay);
        double g = sineGain(*b, c.freq, 0.5f, (int)(c.delay * SR) + 2000, 4800);
        double expect = analytic(*b, c.freq, BBDLine::DEFAULT_ORDER);
        CHECK_CLOSE(20 * log10(g), 20 * log10(expect), 0.2);
      }
      BBDLine::destroy(b);
    }
    {
      TEST("clock step: continuous, pitch by the clock ratio");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.1f);
      const float f0 = 500;
      const int step = 12000;
      const int len = step + 4800 + 2400;
      float prev = 0, maxDiffBefore = 0, maxDiffAfter = 0;
      int crossings = 0;
      float last = 0;
      for(int n = 0; n < len; ++n){
        if(n == step)
          b->setDelay(0.05f);
        float y = b->process(0.5f * sinf(2 * (float)M_PI * f0 * n / SR));
        float diff = fabsf(y - prev);
        if(n > 6000 && n < step)
          maxDiffBefore = max(maxDiffBefore, diff);
        if(n >= step && n < step + 2400)
          maxDiffAfter = max(maxDiffAfter, diff);
        // the transit after the step, 50 ms: samples written at the old
        // clock, read twice as fast, an octave up; count over 40 ms of it
        if(n >= step + 240 && n < step + 2160 && last < 0 && y >= 0)
          ++crossings;
        last = y;
        prev = y;
      }
      // no jump: the slope at most the octave's (twice the steady one),
      // with the filters' overshoot at the corner
      CHECK(maxDiffAfter < 2.5f * maxDiffBefore);
      CHECK_CLOSE((float)crossings, 2 * f0 * 0.04f, 1.0f);
      BBDLine::destroy(b);
    }
    {
      TEST("random clock: bounded");
      BBDLine* b = BBDLine::create(SR);
      RandomSource rng(5);
      bool finite = true;
      float peak = 0;
      for(int block = 0; block < 3000; ++block){
        float clock = BBDLine::MIN_CLOCK * powf(BBDLine::MAX_CLOCK / BBDLine::MIN_CLOCK, 0.5f + 0.5f * rng.nextBipolar());
        b->setClock(clock);
        for(int i = 0; i < 32; ++i){
          float y = b->process(0.5f * rng.nextBipolar());
          finite = finite && y == y;
          peak = max(peak, fabsf(y));
        }
      }
      CHECK(finite);
      CHECK(peak < 2.0f);
      BBDLine::destroy(b);
    }
    {
      TEST("long run keeps its level");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.0347f);
      const float f0 = 1000;
      double first = 0, lastLevel = 0;
      const int len = 48000 * 40;
      for(int n = 0; n < len; ++n){
        float ph = 2 * (float)M_PI * f0 * (n % 48) / SR;
        float y = b->process(0.5f * sinf(ph));
        if(n >= 4800 && n < 9600)
          first += y * y;
        if(n >= len - 4800)
          lastLevel += y * y;
      }
      CHECK_CLOSE(10 * log10(lastLevel / first), 0.0, 0.01);
      BBDLine::destroy(b);
    }
    {
      TEST("blocks match samples");
      BBDLine* a = BBDLine::create(SR);
      BBDLine* b = BBDLine::create(SR);
      FloatArray in = FloatArray::create(32);
      FloatArray out = FloatArray::create(32);
      RandomSource rng(9);
      bool same = true;
      for(int block = 0; block < 500; ++block){
        float d = 0.02f + 0.01f * (block % 7);
        a->setDelay(d);
        b->setDelay(d);
        for(int i = 0; i < 32; ++i)
          in[i] = rng.nextBipolar();
        a->process(in, out);
        for(int i = 0; i < 32; ++i)
          same = same && out[i] == b->process(in[i]);
      }
      CHECK(same);
      FloatArray::destroy(in);
      FloatArray::destroy(out);
      BBDLine::destroy(a);
      BBDLine::destroy(b);
    }
    {
      TEST("compander");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.1f);
      double plain = sineGain(*b, 1000, 0.25f, 9600, 9600);
      b->setCompander(true);
      double companded = sineGain(*b, 1000, 0.25f, 9600, 9600);
      CHECK_CLOSE(20 * log10(companded / plain), 0.0, 0.5);
      // bucket noise in silence, with and without
      b->setNoise(0.001f);
      double on = 0, off = 0;
      for(int k = 0; k < 2; ++k){
        b->setCompander(k == 0);
        b->reset();
        double e = 0;
        for(int n = 0; n < 48000; ++n){
          float y = b->process(0.0f);
          if(n >= 24000)
            e += y * y;
        }
        (k == 0 ? on : off) = e / 24000;
      }
      CHECK(off > 0);
      CHECK(10 * log10(on / off) < -30);
      BBDLine::destroy(b);
    }
    {
      TEST("compander: a burst's echo has the steady-state gain");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.1f);
      b->setCompander(true);
      double steady = sineGain(*b, 1000, 0.25f, 9600, 9600);
      for(float amp : {0.25f, 0.025f}){
        b->reset();
        double in = 0, out = 0;
        for(int n = 0; n < 14400; ++n){
          float x = burst(n, 1000, amp, 2400);
          in += x * x;
          float y = b->process(x);
          out += y * y;
        }
        CHECK_CLOSE(10 * log10(out / in), 20 * log10(steady), 0.1);
      }
      BBDLine::destroy(b);
    }
    {
      TEST("compander: a recirculated burst decays");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.3f);
      b->setCompander(true);
      b->setNoise(0.001f);
      float y = 0, peak = 0;
      for(int n = 0; n < 20 * 48000; ++n){
        y = b->process(burst(n, 1000, 0.5f, 2400) + 0.7f * y);
        if(n >= 19 * 48000)
          peak = max(peak, fabsf(y));
      }
      CHECK(peak > 0);
      CHECK(20 * log10(peak) < -100);
      BBDLine::destroy(b);
    }
    {
      TEST("leak");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.3f);
      b->setLeak(1.0f);
      float y = 0;
      for(int n = 0; n < 24000; ++n)
        y = b->process(1.0f);
      CHECK_CLOSE(y, expf(-0.3f), 1e-4f);
      b->setLeak(0);
      for(int n = 0; n < 24000; ++n)
        y = b->process(1.0f);
      CHECK_CLOSE(y, 1.0f, 1e-4f);
      BBDLine::destroy(b);
    }
    {
      TEST("stages");
      BBDLine* b = BBDLine::create(SR, 4096);
      b->setStages(1024);
      CHECK_EQUAL(b->getStages(), 1024);
      b->setClock(20480);
      CHECK_CLOSE(b->getDelay(), 512 / 20480.0f, 1e-6f);
      double centroid, sum;
      impulse(*b, 4000, centroid, sum);
      CHECK_CLOSE(centroid, expectedDelay(*b, BBDLine::DEFAULT_ORDER), 0.25);
      b->setStages(100000);
      CHECK_EQUAL(b->getStages(), 4096);
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filters: unity at DC, the c11 response at every delay");
      BBDLine* b = BBDLine::create(SR);
      b->setTracking(0.33f, 8000);
      CHECK(!b->getFixedFilters());
      b->setFixedFilters(true);
      CHECK(b->getFixedFilters());
      b->setDelay(0.15f);
      double mean = 0;
      for(int n = 0; n < 19200; ++n){
        float y = b->process(1.0f);
        if(n >= 14400)
          mean += y;
      }
      CHECK_CLOSE(mean / 4800, 1.0, 1e-3);
      // re 1 kHz, the hold's sinc taken out: the circuit's peak (+0.8 dB at
      // 2 kHz) and its fall (-6.5 dB at 4 kHz), whatever the clock
      const double fs[] = {500, 2000, 3000, 4000, 5000, 6000};
      for(float d : {0.08f, 0.15f, 0.3f}){
        b->setDelay(d);
        double clock = b->getClock();
        int settle = (int)(d * SR) + 4800;
        double g1 = toneDb(*b, 1000, 1000, settle) - 20 * log10(sinc(1000, clock));
        CHECK_CLOSE(g1, 20 * log10(c11In(1000) * c11Out(1000)), 0.02);
        for(double f : fs){
          double g = toneDb(*b, f, f, settle) - 20 * log10(sinc(f, clock)) - g1;
          double expect = 20 * log10(c11In(f) * c11Out(f) / (c11In(1000) * c11Out(1000)));
          CHECK_CLOSE(g, expect, f < 6000 ? 0.05 : 0.5);
        }
      }
      CHECK_CLOSE(20 * log10(c11In(2000) * c11Out(2000) / (c11In(1000) * c11Out(1000))), 0.77, 0.01);
      CHECK_CLOSE(20 * log10(c11In(4000) * c11Out(4000) / (c11In(1000) * c11Out(1000))), -6.50, 0.01);
      // the tracking filters back
      b->setFixedFilters(false);
      b->setDelay(0.3f);
      double g = toneDb(*b, 2000, 2000, (int)(0.3f * SR) + 4800);
      CHECK_CLOSE(g, 20 * log10(analytic(*b, 2000, BBDLine::DEFAULT_ORDER)), 0.2);
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filters: images at 10 kHz");
      // a sine at f_clk - 10 kHz comes out of the hold at 10 kHz too, at
      // |H_in(f)| |sinc(10k / f_clk)| |H_out(10k)|: the steep fixed H_out
      // holds it lower than the tracking Butterworth at the same delay
      BBDLine* b = BBDLine::create(SR);
      b->setTracking(0.33f, 8000);
      for(float d : {0.08f, 0.15f}){
        b->setFixedFilters(false);
        b->setDelay(d);
        double clock = b->getClock();
        double fi = clock - 10000;
        int settle = (int)(d * SR) + 4800;
        double tracking = toneDb(*b, fi, 10000, settle);
        b->setFixedFilters(true);
        double fixed = toneDb(*b, fi, 10000, settle);
        double expect = 20 * log10(c11In(fi) * sinc(10000, clock) * c11Out(10000));
        CHECK_CLOSE(fixed, expect, 1.0);
        CHECK(fixed < tracking - 4);
        CHECK(fixed < (d < 0.1f ? -70 : -45));
      }
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filters: blocks match samples, switching stays bounded");
      BBDLine* a = BBDLine::create(SR);
      BBDLine* b = BBDLine::create(SR);
      a->setFixedFilters(true);
      b->setFixedFilters(true);
      FloatArray in = FloatArray::create(32);
      FloatArray out = FloatArray::create(32);
      RandomSource rng(3);
      bool same = true, finite = true;
      float peak = 0;
      for(int block = 0; block < 500; ++block){
        float d = 0.02f + 0.01f * (block % 7);
        a->setDelay(d);
        b->setDelay(d);
        for(int i = 0; i < 32; ++i)
          in[i] = 0.5f * rng.nextBipolar();
        a->process(in, out);
        for(int i = 0; i < 32; ++i)
          same = same && out[i] == b->process(in[i]);
        if(block % 50 == 49){
          a->setFixedFilters(block % 100 == 49);
          b->setFixedFilters(block % 100 == 49);
        }
        for(int i = 0; i < 32; ++i){
          finite = finite && out[i] == out[i];
          peak = max(peak, fabsf(out[i]));
        }
      }
      CHECK(same);
      CHECK(finite);
      CHECK(peak < 2.0f);
      FloatArray::destroy(in);
      FloatArray::destroy(out);
      BBDLine::destroy(a);
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filter scale: 1 by default, clamped, the c11 response at f / k");
      BBDLine* b = BBDLine::create(SR);
      CHECK_EQUAL(b->getFixedFilterScale(), 1.0f);
      b->setFixedFilterScale(10);
      CHECK_EQUAL(b->getFixedFilterScale(), BBDLine::MAX_FIXED_SCALE);
      b->setFixedFilterScale(0);
      CHECK_EQUAL(b->getFixedFilterScale(), BBDLine::MIN_FIXED_SCALE);
      b->setFixedFilters(true);
      b->setDelay(0.15f);
      double clock = b->getClock();
      int settle = (int)(0.15f * SR) + 4800;
      for(float k : {0.5f, 1.5f}){
        b->setFixedFilterScale(k);
        double mean = 0;
        b->reset();
        for(int n = 0; n < 19200; ++n){
          float y = b->process(1.0f);
          if(n >= 14400)
            mean += y;
        }
        CHECK_CLOSE(mean / 4800, 1.0, 1e-3);
        double g1 = toneDb(*b, 1000, 1000, settle) - 20 * log10(sinc(1000, clock));
        CHECK_CLOSE(g1, 20 * log10(c11In(1000 / k) * c11Out(1000 / k)), 0.02);
        for(double f : {500.0, 2000.0, 3000.0, 4000.0}){
          double g = toneDb(*b, f, f, settle) - 20 * log10(sinc(f, clock)) - g1;
          double expect = 20 * log10(c11In(f / k) * c11Out(f / k) /
                                     (c11In(1000 / k) * c11Out(1000 / k)));
          CHECK_CLOSE(g, expect, 0.05);
        }
      }
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filter scale: kept, and no effect, while the tracking filters are on");
      BBDLine* a = BBDLine::create(SR);
      BBDLine* b = BBDLine::create(SR);
      b->setFixedFilterScale(0.5f);
      CHECK_EQUAL(b->getFixedFilterScale(), 0.5f);
      RandomSource rng(5);
      bool same = true;
      for(int block = 0; block < 300; ++block){
        float d = 0.05f + 0.002f * (block % 11);
        a->setDelay(d);
        b->setDelay(d);
        for(int i = 0; i < 32; ++i){
          float x = 0.5f * rng.nextBipolar();
          same = same && a->process(x) == b->process(x);
        }
      }
      CHECK(same);
      // switched on, the fixed filters take the kept scale: at 3.6 kHz
      // the circuit's response at 7.2 kHz
      b->setFixedFilters(true);
      b->setDelay(0.15f);
      double clock = b->getClock();
      int settle = (int)(0.15f * SR) + 4800;
      double g = toneDb(*b, 3600, 3600, settle) - 20 * log10(sinc(3600, clock));
      CHECK_CLOSE(g, 20 * log10(c11In(7200) * c11Out(7200)), 0.1);
      BBDLine::destroy(a);
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filter scale: swept every block, blocks match samples, no steps");
      BBDLine* a = BBDLine::create(SR);
      BBDLine* b = BBDLine::create(SR);
      a->setFixedFilters(true);
      b->setFixedFilters(true);
      a->setDelay(0.05f);
      b->setDelay(0.05f);
      FloatArray in = FloatArray::create(32);
      FloatArray out = FloatArray::create(32);
      bool same = true, finite = true;
      float peak = 0, step = 0, last = 0;
      int n = 0;
      // 0.45 to 1.2 and back once a second, a 440 Hz sine of amplitude 0.5:
      // a sample-to-sample step stays near the sine's own through the line,
      // 0.5 x 2 pi 440 / fs = 0.029 (0.0299 swept)
      for(int block = 0; block < 3000; ++block){
        float k = expf(logf(0.45f) + (logf(1.2f) - logf(0.45f)) *
                       (0.5f - 0.5f * cosf(2 * (float)M_PI * block * 32 / SR)));
        a->setFixedFilterScale(k);
        b->setFixedFilterScale(k);
        for(int i = 0; i < 32; ++i, ++n)
          in[i] = 0.5f * sinf(2 * (float)M_PI * 440 * n / SR);
        a->process(in, out);
        for(int i = 0; i < 32; ++i){
          same = same && out[i] == b->process(in[i]);
          finite = finite && out[i] == out[i];
          peak = max(peak, fabsf(out[i]));
          if(block >= 200)
            step = max(step, fabsf(out[i] - last));
          last = out[i];
        }
      }
      CHECK(same);
      CHECK(finite);
      CHECK(peak < 0.6f);
      CHECK(step < 0.031f);
      FloatArray::destroy(in);
      FloatArray::destroy(out);
      BBDLine::destroy(a);
      BBDLine::destroy(b);
    }
    {
      TEST("compander reference: the compressed level, the same round trip");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.15f);
      b->setCompander(true);
      CHECK_EQUAL(b->getCompanderReference(), BBDLine::COMPANDER_REF);
      const float amp = 0.5f;
      // avg|u| of a sine
      const double avg = amp * 2 / M_PI;
      double gain[2];
      for(int k = 0; k < 2; ++k){
        float ref = k == 0 ? BBDLine::COMPANDER_REF : BBDLine::C11_COMPANDER_REF;
        b->setCompanderReference(ref);
        b->reset();
        double level = 0;
        for(int n = 0; n < 9600; ++n){
          b->process(amp * sinf(2 * (float)M_PI * 1000 * (n % 48) / SR));
          if(n >= 4800)
            level += b->getCompressedLevel();
        }
        // avg|v|^2 = REF avg|u|: the circuit's compressor reads +4.55 dB at
        // 0.5 V, the default REF 2.5 dB under it
        CHECK_CLOSE(20 * log10(level / 4800), 10 * log10(ref * avg), 0.05);
        gain[k] = sineGain(*b, 1000, 0.25f, 9600, 9600);
      }
      CHECK_CLOSE(20 * log10(gain[1] / gain[0]), 0.0, 0.02);
      CHECK_EQUAL(b->getCompanderReference(), BBDLine::C11_COMPANDER_REF);
      // the line's noise under a steady sine falls by 10 log10 of the REFs'
      // ratio: the compressed signal sits higher against it
      double noise[2];
      for(int k = 0; k < 2; ++k){
        b->setCompanderReference(k == 0 ? BBDLine::COMPANDER_REF : BBDLine::C11_COMPANDER_REF);
        double e[2];
        for(int z = 0; z < 2; ++z){
          b->setNoise(z ? 0.001f : 0);
          b->reset();
          e[z] = 0;
          float y0[4800];
          for(int n = 0; n < 14400; ++n){
            float y = b->process(0.25f * sinf(2 * (float)M_PI * 1000 * (n % 48) / SR));
            if(n >= 9600){
              if(z == 0)
                y0[n - 9600] = y;
              else
                e[1] += (y - y0[n - 9600]) * (y - y0[n - 9600]);
            }
          }
        }
        noise[k] = e[1];
      }
      CHECK_CLOSE(10 * log10(noise[1] / noise[0]), -10 * log10(BBDLine::C11_COMPANDER_REF / BBDLine::COMPANDER_REF), 0.5);
      // a change mid-signal carries the envelope over to the new level
      b->setNoise(0);
      b->reset();
      for(int n = 0; n < 4800; ++n)
        b->process(amp * sinf(2 * (float)M_PI * 1000 * (n % 48) / SR));
      float before = b->getCompressedLevel();
      b->setCompanderReference(BBDLine::COMPANDER_REF);
      CHECK_CLOSE(b->getCompressedLevel() / before, sqrtf(BBDLine::COMPANDER_REF / BBDLine::C11_COMPANDER_REF), 1e-5f);
      b->setCompanderReference(0);
      CHECK_EQUAL(b->getCompanderReference(), BBDLine::COMPANDER_REF);
      BBDLine::destroy(b);
    }
    {
      TEST("fixed filters and the c11 compander: a burst's echo has the steady-state gain");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.15f);
      b->setFixedFilters(true);
      b->setCompander(true);
      b->setCompanderReference(BBDLine::C11_COMPANDER_REF);
      double steady = sineGain(*b, 1000, 0.25f, 9600, 9600);
      for(float amp : {0.25f, 0.025f}){
        b->reset();
        double in = 0, out = 0;
        for(int n = 0; n < 19200; ++n){
          float x = burst(n, 1000, amp, 2400);
          in += x * x;
          float y = b->process(x);
          out += y * y;
        }
        // the compressor's floor (REF COMPANDER_FLOOR, higher at this REF)
        // gates the quiet burst's edges: 0.10 dB under at 0.025, against
        // 0.08 at the default REF and the tracking filters
        CHECK_CLOSE(10 * log10(out / in), 20 * log10(steady), amp < 0.1f ? 0.15 : 0.05);
      }
      BBDLine::destroy(b);
    }
    {
      TEST("couplings: off by default, the line's two high-passes");
      BBDLine* b = BBDLine::create(SR, 8192);
      CHECK(!b->getCouplings());
      b->setDelay(0.15f);
      b->setFixedFilters(true);
      double g8[2], g1k[2];
      for(int k = 0; k < 2; ++k){
        b->setCouplings(k == 1);
        g8[k] = sineGain(*b, 8, 0.25f, 96000, 48000);
        g1k[k] = sineGain(*b, 1000, 0.25f, 9600, 9600);
      }
      CHECK(b->getCouplings());
      // 1.468 and 8.181 Hz one-poles
      double hp = 8 / sqrt(64 + 1.46776 * 1.46776) * 8 / sqrt(64 + 8.18089 * 8.18089);
      CHECK_CLOSE(20 * log10(g8[1] / g8[0]), 20 * log10(hp), 0.02);
      CHECK_CLOSE(20 * log10(g1k[1] / g1k[0]), 0.0, 0.005);
      // a DC step dies away
      b->reset();
      float y = 0;
      for(int n = 0; n < 96000; ++n)
        y = b->process(0.5f);
      CHECK(fabsf(y) < 1e-3f);
      BBDLine::destroy(b);
    }
    {
      TEST("couplings with the compander: the steady round trip, the compressed level, DC held");
      BBDLine* b = BBDLine::create(SR, 8192);
      b->setDelay(0.15f);
      b->setFixedFilters(true);
      b->setCompander(true);
      b->setCompanderReference(BBDLine::C11_COMPANDER_REF);
      double g[2];
      for(int k = 0; k < 2; ++k){
        b->setCouplings(k == 1);
        g[k] = sineGain(*b, 1000, 0.25f, 19200, 9600);
      }
      // 47 and 24 Hz high-passes at 1 kHz, C10 inside the compressor's loop
      CHECK_CLOSE(20 * log10(g[1] / g[0]), 0.0, 0.05);
      const float amp = 0.5f;
      b->reset();
      double level = 0;
      for(int n = 0; n < 14400; ++n){
        b->process(amp * sinf(2 * (float)M_PI * 1000 * (n % 48) / SR));
        if(n >= 9600)
          level += b->getCompressedLevel();
      }
      CHECK_CLOSE(20 * log10(level / 4800), 10 * log10(BBDLine::C11_COMPANDER_REF * amp * 2 / M_PI), 0.05);
      // a DC step from silence: C6 blocks it, the DC loop settles the
      // compressor's output, the line's couplings take out what is left
      b->reset();
      float y = 0, peak = 0;
      bool finite = true;
      for(int n = 0; n < 4 * 48000; ++n){
        y = b->process(0.5f);
        finite = finite && y == y;
        peak = max(peak, fabsf(y));
      }
      CHECK(finite);
      CHECK(peak < 2.0f);
      CHECK(fabsf(y) < 1e-3f);
      BBDLine::destroy(b);
    }
    {
      TEST("couplings: blocks match samples, a random clock and switching stay bounded");
      BBDLine* a = BBDLine::create(SR);
      BBDLine* b = BBDLine::create(SR);
      for(BBDLine* l : {a, b}){
        l->setFixedFilters(true);
        l->setCompander(true);
        l->setCompanderReference(BBDLine::C11_COMPANDER_REF);
        l->setCouplings(true);
      }
      FloatArray in = FloatArray::create(32);
      FloatArray out = FloatArray::create(32);
      RandomSource rng(5);
      bool same = true, finite = true;
      float peak = 0;
      for(int block = 0; block < 1500; ++block){
        float d = 0.02f + 0.28f * rng.nextFloat();
        a->setDelay(d);
        b->setDelay(d);
        // bursts and silences
        float lv = (block / 100) % 2 ? 0.5f : (block / 50) % 2 ? 0.01f : 0;
        for(int i = 0; i < 32; ++i)
          in[i] = lv * rng.nextBipolar();
        a->process(in, out);
        for(int i = 0; i < 32; ++i)
          same = same && out[i] == b->process(in[i]);
        if(block % 300 == 299){
          a->setCouplings(block % 600 == 299);
          b->setCouplings(block % 600 == 299);
        }
        for(int i = 0; i < 32; ++i){
          finite = finite && out[i] == out[i];
          peak = max(peak, fabsf(out[i]));
        }
      }
      CHECK(same);
      CHECK(finite);
      CHECK(peak < 4.0f);
      FloatArray::destroy(in);
      FloatArray::destroy(out);
      BBDLine::destroy(a);
      BBDLine::destroy(b);
    }
    {
      TEST("reset");
      BBDLine* b = BBDLine::create(SR);
      b->setDelay(0.01f);
      RandomSource rng(1);
      for(int k = 0; k < 2; ++k){
        // then with the couplings and the compander
        b->setCouplings(k == 1);
        b->setCompander(k == 1);
        for(int n = 0; n < 4800; ++n)
          b->process(rng.nextBipolar());
        b->reset();
        bool silent = true;
        for(int n = 0; n < 4800; ++n)
          silent = silent && b->process(0.0f) == 0.0f;
        CHECK(silent);
      }
      BBDLine::destroy(b);
    }
    {
      TEST("BBDLine: hot input at extreme settings, finite and bounded");
      // +-1e6 in, X. The compressor's gain is at most 1 / COMPANDER_FLOOR (100 X into the line), the line and its
      // filters gain a little (overshoot), and the expander multiplies by its envelope over the reference: within
      // (200 X)^2 / MIN_COMPANDER_REF, 4e19
      BBDLine* b = BBDLine::create(SR, 4096);
      const float x[] = {0, 1e-30f, 1e30f, -1e30f, 1, 20000, -5, 0.01f};
      float in[64], out[64];
      bool ok = true;
      for(int k = 0; k < 150; ++k){ // 2 s, new settings every 10 blocks
        b->setCompander(k & 1);
        b->setCouplings(k & 2);
        b->setFixedFilters(k & 4);
        if(k & 8)
          b->setClock(x[k % 8]);
        else
          b->setDelay(x[k % 8]);
        b->setTracking(x[(k + 1) % 8], x[(k + 2) % 8]);
        b->setFixedFilterScale(x[(k + 3) % 8]);
        b->setCompanderTime(x[(k + 4) % 8]);
        b->setCompanderReference(x[(k + 5) % 8]);
        b->setNoise(x[(k + 6) % 8]);
        b->setLeak(x[(k + 7) % 8]);
        b->setStages(k % 3 == 0 ? 0 : k % 3 == 1 ? 1000 : 1u << 30);
        for(int n = 0; n < 10; ++n){
          for(int i = 0; i < 64; ++i)
            in[i] = hotSample(1e6f);
          FloatArray fin(in, 64), fout(out, 64);
          b->process(fin, fout);
          ok = ok && boundedSamples(out, 64, 4e19f);
        }
      }
      CHECK(ok);
      BBDLine::destroy(b);
    }
  }
};
