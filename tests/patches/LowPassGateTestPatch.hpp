#include "TestPatch.hpp"
#include "LowPassGate.h"
#include "RandomLFO.h"

/*
 * Unit test for LowPassGate.h. tanApprox within 3e-5 relative up to
 * 0.45 fs. The vactrol against its closed forms: the attack from dark to
 * v = 0.5 and 0.9, and the decay from 1 to 0.1 and 0.01, within 0.5% of the
 * time; without level dependence a plain exponential (1 / e at tau); the
 * attack faster than the release, and both faster when bright. The 2-pole
 * at fixed control: the steady-state gain of a sine against the bilinear-
 * mapped 1 / (s^2 + s / Q + 1) at the light's cutoff, LOWPASS at three Q and
 * BOTH at Q = 0.4 times v; VCA mode is the input times v. Pings: the peak
 * against the closed-form attack over the ping time, the fall from it to
 * -20 dB and -40 dB against the closed-form decay, louder pings lasting
 * longer to the same depth below their own peak. Per-sample control held
 * matches the held control, blocks match samples, reset clears, and loud
 * noise under random control at Q = 10 stays finite and bounded.
 *
 * The circuit mode: eq. 39's resistance (within 1e-5 of it in double, so
 * not the device's table expf and logf) and its dark floor, the current
 * map's segments; the steady-state gain of a sine in each column at four
 * lights against Fig. 1's nodal |H(j w)| within 0.1 dB, where the circuit
 * is within 30 dB of its DC level; a strike's 1 kHz tone falling 20 dB in
 * about 1 s (the circuit's 1018 ms) where the default mode takes 0.15;
 * blocks against samples, and a gate switched on and off again as one
 * never switched; float against LowPassGateCircuit<double> on the same
 * light within 1e-4 relative RMS; loud noise under random control and
 * pings finite and bounded.
 */
class LowPassGateTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;

  static double lp2Gain(double f, double fc, double Q){
    double w = tan(M_PI * f / SR) / tan(M_PI * fc / SR);
    double re = 1 - w * w, im = w / Q;
    return 1.0 / sqrt(re * re + im * im);
  }

  // steady-state gain of a sine at f, over whole cycles, with the light held at its level
  static double sineGain(LowPassGate& z, double f, float amp){
    float level = z.getLevel();
    z.reset();
    z.setLevel(level);
    const int settle = (int)SR / 2;
    int cycles = (int)ceil(f * 0.5);
    int n = (int)round(cycles * SR / f);
    double phase = 0, step = 2 * M_PI * f / SR;
    for(int i = 0; i < settle; ++i, phase += step)
      z.process(amp * (float)sin(phase));
    double re = 0, im = 0;
    for(int i = 0; i < n; ++i, phase += step){
      double y = z.process(amp * (float)sin(phase));
      re += y * sin(phase);
      im += y * cos(phase);
    }
    return 2 * sqrt(re * re + im * im) / n / amp;
  }

  // samples (interpolated) for the light to cross target, driving the vactrol at control c
  static double crossing(LowPassGate& z, float c, float target){
    z.setControl(c);
    bool rising = target > z.getLevel();
    float last = z.getLevel();
    for(int i = 0; i < 60 * (int)SR; ++i){
      z.process(0.0f);
      float now = z.getLevel();
      if(rising ? now >= target : now <= target)
        return i + (target - last) / (now - last);
      last = now;
    }
    return -1;
  }

  static double attackTime(double tau, double d, double v){
    return tau * log((1 + d * v) / (1 - v)) / (1 + d);
  }
  static double decayTime(double tau, double d, double v0, double v1){
    return tau * (log(v0 / v1) + log((1 + d * v1) / (1 + d * v0)));
  }

  LowPassGateTestPatch(){
    {
      TEST("tanApprox");
      float err = 0;
      for(float f = 10; f <= 0.45f * SR; f *= 1.05f){
        float x = (float)M_PI * f / SR;
        err = max(err, fabsf(LowPassGate::tanApprox(x) / tanf(x) - 1));
      }
      debugMessage("tan relative error", err);
      CHECK(err < 3e-5);
    }
    {
      TEST("vactrol attack, closed form");
      LowPassGate z(SR);
      z.setMode(LowPassGate::VCA);
      double worst = 0;
      for(float v : {0.5f, 0.9f}){
        z.reset();
        double t = crossing(z, 1, v) / SR;
        double want = attackTime(0.012, 3, v);
        worst = max(worst, fabs(t / want - 1));
      }
      debugMessage("attack time error", (float)worst);
      CHECK(worst < 0.005);
    }
    {
      TEST("vactrol decay, closed form");
      LowPassGate z(SR);
      z.setMode(LowPassGate::VCA);
      double worst = 0;
      for(float v : {0.1f, 0.01f}){
        z.setLevel(1);
        double t = crossing(z, 0, v) / SR;
        double want = decayTime(0.25, 3, 1, v);
        worst = max(worst, fabs(t / want - 1));
      }
      debugMessage("decay time error", (float)worst);
      CHECK(worst < 0.005);
    }
    {
      TEST("no level dependence: exponential");
      LowPassGate z(SR);
      z.setMode(LowPassGate::VCA);
      z.setLevelDependence(0);
      z.setDecay(100);
      z.setAttack(5);
      z.setLevel(1);
      CHECK_CLOSE(crossing(z, 0, expf(-1)) / SR, 0.1, 2e-4);
      z.reset();
      CHECK_CLOSE(crossing(z, 1, 1 - expf(-1)) / SR, 0.005, 2e-5);
    }
    {
      TEST("attack faster than release, both faster when bright");
      LowPassGate z(SR);
      z.reset();
      double up = crossing(z, 1, 0.5f);
      z.setLevel(1);
      double down = crossing(z, 0, 0.5f);
      debugMessage("0 to 0.5, 1 to 0.5 (samples)", (float)up, (float)down);
      CHECK(up > 0 && up * 10 < down);
      // the decay's first 6 dB (1 to 0.5) is quicker than its next (0.5 to 0.25)
      double next = crossing(z, 0, 0.25f);
      CHECK(down < next);
      z.reset();
      double low = crossing(z, 0.2f, 0.1f);
      z.setLevel(0.8f);
      double high = crossing(z, 1, 0.9f);
      CHECK(high < low);
    }
    {
      TEST("2-pole at fixed control");
      LowPassGate z(SR);
      double worst = 0;
      const float freqs[] = {50, 200, 1000, 3000, 8000, 15000};
      for(LowPassGate::Mode m : {LowPassGate::LOWPASS, LowPassGate::BOTH}){
        z.setMode(m);
        for(float Q : {(float)M_SQRT1_2, 2.0f, 5.0f}){
          z.setQ(Q);
          double q = m == LowPassGate::BOTH ? LowPassGate::BOTH_Q : Q;
          for(float c : {0.2f, 0.5f, 0.9f}){
            z.setControl(c);
            z.setLevel(c);
            double fc = z.getCutoff();
            for(float f : freqs){
              double want = lp2Gain(f, fc, q) * (m == LowPassGate::BOTH ? c : 1.0);
              double got = sineGain(z, f, 1e-2f);
              worst = max<double>(worst, fabs(20 * log10(got / want)));
            }
          }
        }
      }
      debugMessage("2-pole worst dB", (float)worst);
      CHECK(worst < 0.01);
    }
    {
      TEST("VCA mode");
      LowPassGate z(SR);
      z.setMode(LowPassGate::VCA);
      z.setControl(0.3f);
      z.setLevel(0.3f);
      bool exact = true;
      for(int i = 0; i < 1000; ++i){
        float x = sinf(i * 0.1f);
        exact = exact && z.process(x) == x * z.getLevel();
      }
      CHECK(exact);
      CHECK_CLOSE(z.getLevel(), 0.3f, 1e-6f);
    }
    {
      TEST("ping peak and decay");
      LowPassGate z(SR);
      z.setMode(LowPassGate::VCA);
      double prevLong = 0;
      for(float level : {0.25f, 0.5f, 1.0f}){
        z.reset();
        z.ping(level);
        float peak = 0;
        int at = 0;
        for(int i = 0; i < (int)SR; ++i){
          z.process(0.0f);
          if(z.getLevel() > peak){
            peak = z.getLevel();
            at = i;
          }
        }
        // the closed-form attack towards c = level over 8 ms: with u = v / level,
        // ln((1 + d level u) / (1 - u)) = (1 + d level) t / tau
        double E = exp((1 + 3 * level) * 0.008 / 0.012);
        double wantPeak = level * (E - 1) / (E + 3 * level);
        CHECK(at == 383);
        CHECK(fabs(peak / wantPeak - 1) < 0.005);
        z.setLevel(peak);
        double t20 = crossing(z, 0, peak * 0.1f) / SR;
        z.setLevel(peak);
        double t40 = crossing(z, 0, peak * 0.01f) / SR;
        double w20 = decayTime(0.25, 3, peak, peak * 0.1), w40 = decayTime(0.25, 3, peak, peak * 0.01);
        debugMessage("ping level, peak, -20 dB s", level, peak, (float)t20);
        CHECK(fabs(t20 / w20 - 1) < 0.005);
        CHECK(fabs(t40 / w40 - 1) < 0.005);
        // a quieter ping is slower to fall its first 20 dB
        CHECK(prevLong == 0 || t20 < prevLong);
        prevLong = t20;
      }
    }
    {
      TEST("per-sample control and blocks");
      LowPassGate a(SR), b(SR), c(SR);
      static float in[960], ya[960], yb[960], yc[960], ctrl[960];
      for(int i = 0; i < 960; ++i){
        in[i] = sinf(i * 0.05f);
        ctrl[i] = 0.7f;
      }
      a.setControl(0.7f);
      a.ping(1);
      b.ping(1);
      c.setControl(0.7f);
      c.ping(1);
      for(int i = 0; i < 960; i += 32){
        a.process(in + i, ya + i, 32);
        b.process(in + i, yb + i, ctrl + i, 32);
      }
      for(int i = 0; i < 960; ++i)
        yc[i] = c.process(in[i]);
      bool same = true;
      for(int i = 0; i < 960; ++i)
        same = same && ya[i] == yb[i] && ya[i] == yc[i];
      CHECK(same);
      CHECK_EQUAL(b.getControl(), 0.7f);
    }
    {
      TEST("reset");
      LowPassGate z(SR);
      z.setControl(1);
      for(int i = 0; i < 4800; ++i)
        z.process(1.0f);
      z.reset();
      CHECK_EQUAL(z.getLevel(), 0.0f);
      z.setControl(0);
      CHECK_EQUAL(z.process(0.0f), 0.0f);
    }
    {
      TEST("loud noise, random control, Q = 10");
      RandomSource rng(7);
      bool finite = true;
      float peak = 0;
      for(LowPassGate::Mode m : {LowPassGate::LOWPASS, LowPassGate::VCA, LowPassGate::BOTH}){
        LowPassGate z(SR);
        z.setMode(m);
        z.setQ(100);
        z.setRange(0, 1e6f);
        CHECK_CLOSE(z.getMaxCutoff(), 0.45f * SR, 1e-2f);
        CHECK_EQUAL(z.getQ(), 10.0f);
        static float x[32], y[32], cv[32];
        for(int b = 0; b < 3 * (int)SR / 32; ++b){
          for(int i = 0; i < 32; ++i){
            x[i] = rng.nextBipolar();
            cv[i] = rng.nextBipolar() * 0.75f + 0.5f;
          }
          z.process(x, y, cv, 32);
          for(int i = 0; i < 32; ++i){
            finite = finite && finiteSample(y[i]);
            peak = max(peak, fabsf(y[i]));
          }
        }
      }
      debugMessage("loud noise peak", peak);
      CHECK(finite);
      CHECK(peak < 12.0f);
    }
    {
      TEST("circuit mode: eq. 39 and the current map");
      typedef LowPassGateCircuit<float> N;
      CHECK_CLOSE(N::resistance(1), 3.464f * powf(0.04f, -1.4f) + 1136.212f, 0.05f);
      CHECK_CLOSE(N::resistance(1) / 1450.0f, 1.0f, 2e-3f);
      CHECK_CLOSE(N::resistance(0.025f) / 56.0e3f, 1.0f, 2e-3f);
      // dark: the 10 uA floor, about 35 Mohm
      CHECK_EQUAL(N::resistance(0), N::resistance(10e-6f / 40e-3f));
      CHECK_CLOSE(N::resistance(0) / 34.6e6f, 1.0f, 5e-3f);
      // the block's own exp and log, not the device's table expf and logf
      // (0.5% off); (pow) escapes basicmaths.h's pow macro, fast_powf on Cortex-M
      double worstRf = 0;
      for(int i = 0; i <= 1000; ++i){
        float light = i / 1000.0f;
        double current = max<double>(light, 10e-6 / 40e-3) * 40e-3;
        double rf = 3.464 * (pow)(current, -1.4) + 1136.212;
        worstRf = max(worstRf, fabs(N::resistance(light) / rf - 1));
      }
      debugMessage("eq. 39 relative error", (float)worstRf);
      CHECK(worstRf < 1e-5);
      LowPassGate z(SR);
      CHECK(!z.isCircuit());
      CHECK_EQUAL(z.getCurrent(0), 0.0f);
      CHECK_CLOSE(z.getCurrent(0.4f), 0.1f, 1e-6f);
      CHECK_CLOSE(z.getCurrent(0.2f), 0.05f, 1e-6f);
      CHECK_CLOSE(z.getCurrent(1), 1.0f, 1e-6f);
      CHECK_CLOSE(z.getCurrent(0.7f), 0.55f, 1e-6f);
      z.setCurrentMap(0.5f, 0.2f);
      CHECK_CLOSE(z.getCurrent(0.5f), 0.2f, 1e-6f);
      CHECK_CLOSE(z.getCurrent(0.75f), 0.6f, 1e-6f);
      bool rising = true;
      for(float c = 0.01f; c <= 1; c += 0.01f)
        rising = rising && z.getCurrent(c) > z.getCurrent(c - 0.01f);
      CHECK(rising);
    }
    {
      TEST("circuit mode against Fig. 1's nodal response");
      LowPassGate z(SR);
      z.setCircuit(true);
      double worst = 0;
      const float freqs[] = {30, 200, 1000, 3000, 8000, 15000, 19000};
      for(LowPassGate::Mode m : {LowPassGate::BOTH, LowPassGate::VCA, LowPassGate::LOWPASS}){
        z.setMode(m);
        for(float level : {1.0f, 0.1f, 0.025f, 0.005f}){
          z.setControl(circuitControl(z, level));
          z.setLevel(level);
          double top = circuitGain(m, level, 0);
          for(float f : freqs){
            double want = circuitGain(m, level, f);
            // where the circuit is within 30 dB of its DC level
            if(want < top * 0.0316)
              continue;
            double got = sineGain(z, f, 0.1f);
            worst = max<double>(worst, fabs(20 * log10(got / want)));
          }
        }
      }
      debugMessage("circuit mode worst dB", (float)worst);
      CHECK(worst < 0.1);
    }
    {
      TEST("circuit mode: a strike stays bright");
      double t20[2];
      for(int circuit = 0; circuit < 2; ++circuit){
        LowPassGate z(SR);
        z.setCircuit(circuit);
        z.ping(1);
        // the 1 kHz output's envelope in 2 ms frames, from the strike
        double peak = 0, frames[1000];
        double phase = 0, step = 2 * M_PI * 1000 / SR;
        for(int k = 0; k < 1000; ++k){
          double e = 0;
          for(int i = 0; i < 96; ++i, phase += step){
            double y = z.process((float)sin(phase));
            e += y * y;
          }
          frames[k] = sqrt(e / 48);
          peak = max(peak, frames[k]);
        }
        int k = 0;
        while(k < 1000 && !(frames[k] == peak))
          ++k;
        while(k < 1000 && frames[k] > peak * 0.1)
          ++k;
        t20[circuit] = k * 0.002;
      }
      debugMessage("strike, -20 dB (s): default, circuit", (float)t20[0], (float)t20[1]);
      // the circuit's 1018 ms after its strike (circuit simulation); the default's 148
      CHECK(t20[1] > 0.95 && t20[1] < 1.08);
      CHECK(t20[0] > 0.1 && t20[0] < 0.2);
    }
    {
      TEST("circuit mode: blocks, samples, and off again");
      LowPassGate a(SR), b(SR), c(SR), d(SR), e(SR);
      a.setCircuit(true);
      b.setCircuit(true);
      c.setCircuit(true);
      d.setCircuit(true);
      d.setCircuit(false);
      static float in[960], ya[960], yb[960], yc[960], yd[960], ye[960], ctrl[960];
      for(int i = 0; i < 960; ++i){
        in[i] = sinf(i * 0.05f);
        ctrl[i] = 0.3f;
      }
      for(LowPassGate* g : {&a, &c, &d, &e})
        g->setControl(0.3f);
      for(LowPassGate* g : {&a, &b, &c, &d, &e})
        g->ping(0.5f);
      for(int i = 0; i < 960; i += 32){
        a.process(in + i, ya + i, 32);
        b.process(in + i, yb + i, ctrl + i, 32);
        d.process(in + i, yd + i, 32);
      }
      for(int i = 0; i < 960; ++i){
        yc[i] = c.process(in[i]);
        ye[i] = e.process(in[i]);
      }
      bool same = sameSamples(ya, yb, 960, 1e-6f) && sameSamples(ya, yc, 960, 1e-6f);
      bool off = true, differs = false;
      for(int i = 0; i < 960; ++i){
        off = off && yd[i] == ye[i];
        differs = differs || ya[i] != ye[i];
      }
      CHECK(same);
      CHECK(off);
      CHECK(differs);
    }
    {
      TEST("circuit mode: float against double");
      double worst = 0;
      for(LowPassGate::Mode m : {LowPassGate::BOTH, LowPassGate::VCA, LowPassGate::LOWPASS}){
        LowPassGate z(SR);
        z.setMode(m);
        z.setCircuit(true);
        LowPassGateCircuit<double> ref(SR);
        ref.setColumn(m == LowPassGate::VCA ? LowPassGateCircuit<double>::VCA_COLUMN
                      : m == LowPassGate::LOWPASS ? LowPassGateCircuit<double>::LOWPASS_COLUMN
                      : LowPassGateCircuit<double>::BOTH_COLUMN);
        z.ping(1);
        double err = 0, sum = 0;
        for(int i = 0; i < (int)SR; ++i){
          float x = sinf(2 * (float)M_PI * 1000 * i / SR);
          double y = z.process(x);
          double r = ref.process(x, z.getLevel());
          err += (y - r) * (y - r);
          sum += r * r;
        }
        worst = max<double>(worst, sqrt(err / sum));
      }
      debugMessage("circuit mode fp32 relative RMS", (float)worst);
      CHECK(worst < 1e-4);
    }
    {
      TEST("circuit mode: loud noise, random control");
      RandomSource rng(11);
      bool finite = true;
      float peak = 0;
      for(LowPassGate::Mode m : {LowPassGate::LOWPASS, LowPassGate::VCA, LowPassGate::BOTH}){
        LowPassGate z(SR);
        z.setMode(m);
        z.setCircuit(true);
        z.setAttack(0);
        static float x[32], y[32], cv[32];
        for(int b = 0; b < 3 * (int)SR / 32; ++b){
          for(int i = 0; i < 32; ++i){
            x[i] = rng.nextBipolar();
            cv[i] = rng.nextBipolar() * 0.75f + 0.5f;
          }
          if(b % 50 == 0)
            z.ping(1);
          z.process(x, y, cv, 32);
          for(int i = 0; i < 32; ++i){
            finite = finite && finiteSample(y[i]);
            peak = max(peak, fabsf(y[i]));
          }
        }
      }
      debugMessage("circuit mode loud noise peak", peak);
      CHECK(finite);
      CHECK(peak < 4.0f);
    }
    {
      TEST("LowPassGate: hot input at extreme settings, finite and bounded");
      // linear in the signal: for input up to +-1e6 the output is within the input's level times the 2-pole's peak
      // at Q = 10 (10, with the per-sample cutoff's movement) or the circuit's: 2e7 with margin
      static float x[64], y[64], cv[64];
      for(int circuit = 0; circuit < 2; ++circuit){
        for(LowPassGate::Mode m : {LowPassGate::LOWPASS, LowPassGate::VCA, LowPassGate::BOTH}){
          LowPassGate z(SR);
          z.setMode(m);
          z.setCircuit(circuit);
          z.setQ(LowPassGate::MAX_Q);
          z.setRange(0, SR);
          z.setAttack(0);
          z.setDecay(0);
          z.setLevelDependence(1e30f);
          RandomSource rng(13);
          // the longest run at the most expensive setting
          int blocks = circuit && m == LowPassGate::BOTH ? 2 * (int)SR / 64 : (int)SR / 4 / 64;
          bool bounded = true;
          for(int b = 0; b < blocks; ++b){
            for(int i = 0; i < 64; ++i){
              x[i] = (b & 8) ? (i & 32 ? 1e6f : -1e6f) : rng.nextBipolar() * 1e6f;
              cv[i] = (b & 2) ? (i & 4 ? 1.0f : 0.0f) : rng.nextFloat();
            }
            if(b % 7 == 0)
              z.ping(1);
            if(b & 1)
              z.process(x, y, cv, 64);
            else
              z.process(x, y, 64);
            bounded = bounded && boundedSamples(y, 64, 2e7f);
          }
          CHECK(bounded);
        }
      }
      // extreme finite settings, one at a time
      for(int circuit = 0; circuit < 2; ++circuit){
        for(int which = 0; which < 12; ++which){
          for(float v : {1e30f, -1e30f, 0.0f, 1e-30f}){
            LowPassGate z(SR);
            z.setCircuit(circuit);
            switch(which){
            case 0: z.setAttack(v); break;
            case 1: z.setDecay(v); break;
            case 2: z.setLevelDependence(v); break;
            case 3: z.setRange(v, 1000); break;
            case 4: z.setRange(100, v); break;
            case 5: z.setQ(v); break;
            case 6: z.setControl(v); break;
            case 7: z.setPingTime(v); break;
            case 8: z.setLevel(v); break;
            case 9: z.setCurrentMap(v, 0.1f); break;
            case 10: z.setCurrentMap(0.4f, v); break;
            default: z.setMode(LowPassGate::LOWPASS); z.setQ(LowPassGate::MAX_Q); break;
            }
            RandomSource rng(17);
            bool finite = true;
            for(int b = 0; b < 40; ++b){
              for(int i = 0; i < 64; ++i){
                x[i] = rng.nextBipolar();
                cv[i] = which == 11 ? v : rng.nextFloat();
              }
              if(b % 10 == 0)
                z.ping(which == 11 ? v : 1);
              if(b < 20){
                z.process(x, y, 64);
              }else if(b < 30){
                for(int i = 0; i < 64; ++i)
                  y[i] = z.process(x[i]);
              }else{
                z.process(x, y, cv, 64);
              }
              finite = finite && boundedSamples(y, 64, 100);
            }
            CHECK(finite);
          }
        }
      }
    }
  }

  /** The control whose LED current is level, in the default current map */
  static float circuitControl(LowPassGate& z, float level){
    float knee = z.getCurrentKnee(), at = z.getCurrentLevel();
    return level < at ? level * knee / at : knee + (level - at) * (1 - knee) / (1 - at);
  }

  /** |H(j 2 pi f)| of Fig. 1 at a light (LowPassGateCircuit's H(s), in double) */
  static double circuitGain(LowPassGate::Mode m, double level, double f){
    double rf = 3.464 * pow(max<double>(level, 2.5e-4) * 0.04, -1.4) + 1136.212;
    double g = 1 / rf, ga = 1 / (m == LowPassGate::VCA ? 5e3 : 5e6);
    double c1 = 1e-9, c3 = m == LowPassGate::LOWPASS ? 4.7e-9 : 0, c23 = 220e-12 + c3;
    double w = 2 * M_PI * f;
    double re = g * (g + 2 * ga) - c1 * c23 * w * w;
    double im = (2 * c1 * g + c23 * (g + ga) - c3 * g) * w;
    return g * g / sqrt(re * re + im * im);
  }
};
