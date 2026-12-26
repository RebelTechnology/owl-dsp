#include "TestPatch.hpp"
#include "RcEnvelope.h"

/*
 * Unit test for RcEnvelope: the RC envelope stages follow their exponential
 * curves with the stated times, and gates and triggers move between them.
 */
class RcEnvelopeTestPatch : public TestPatch {
public:
  static constexpr float SR = 48000;
  static constexpr int BLOCK = 64;

  RcEnvelopeTestPatch(){
    testRcAttack();
    testRcDecayRelease();
    testRcGates();
    testHot();
  }

  void testRcAttack(){
    TEST("RcEnvelope attack: an RC charge to the overshoot, 0 to 1 in the attack time");
    const float overshoots[] = {1.2f, 1.5f, 4.0f};
    for(float T : overshoots){
      RcEnvelope* env = RcEnvelope::create(SR);
      env->setOvershoot(T);
      env->setAttack(0.02f);
      env->setDecay(0.5f);
      env->setSustain(0.5f);
      env->gate(true);
      // level after n samples: T - T ((T - 1) / T)^(n / (A sr))
      double worst = 0;
      int n = 0;
      while(env->getStage() == RcEnvelope::kIdle || env->getStage() == RcEnvelope::kAttack){
        float v = env->generate();
        ++n;
        if(env->getStage() == RcEnvelope::kAttack){
          double model = T - T * pow((T - 1.0) / T, n / (0.02 * SR));
          worst = max(worst, fabs(v - model));
        }
        if(n > SR)
          break;
      }
      // float resolution of the per-sample factor near 1 bounds the match
      CHECK(worst < 2e-4);
      if(worst >= 2e-4)
        debugMessage("overshoot, worst", T, (float)worst);
      CHECK(abs(n - 0.02f * SR) <= 1);
      CHECK_EQUAL(env->getLevel(), 1.0f);
      RcEnvelope::destroy(env);
    }
    // a high overshoot is nearly linear, a low one rounded
    RcEnvelope lin(SR), round(SR);
    lin.setOvershoot(100);
    round.setOvershoot(1.05f);
    lin.setAttack(0.01f);
    round.setAttack(0.01f);
    lin.gate(true);
    round.gate(true);
    float l = 0, r = 0;
    for(int i = 0; i < 240; ++i){
      l = lin.generate();
      r = round.generate();
    }
    CHECK_CLOSE(l, 0.5f, 0.01f);
    CHECK(r > 0.75f);
    // an instant attack
    RcEnvelope inst(SR);
    inst.setAttack(0);
    inst.gate(true);
    CHECK_EQUAL(inst.generate(), 1.0f);
  }

  void testRcDecayRelease(){
    TEST("RcEnvelope decay and release reach -60 dB in their times");
    RcEnvelope env(SR);
    env.setAttack(0);
    env.setDecay(0.1f);
    env.setSustain(0.25f);
    env.setRelease(0.2f);
    env.gate(true);
    env.generate(); // at 1
    int n = 0;
    while(env.getStage() == RcEnvelope::kDecay && n < SR){
      float v = env.generate();
      ++n;
      double model = 0.25 + 0.75 * pow(1000.0, -n / (0.1 * SR));
      if(fabs(v - model) > 2e-5){
        CHECK_CLOSE(v, (float)model, 2e-5f);
        break;
      }
    }
    CHECK(abs(n - 0.1f * SR) <= 1);
    CHECK_EQUAL(env.getStage(), RcEnvelope::kSustain);
    for(int i = 0; i < SR; ++i)
      env.generate();
    CHECK_CLOSE(env.getLevel(), 0.25f, 1e-6f);
    env.gate(false);
    float start = env.getLevel();
    n = 0;
    float v = start;
    while(v > start * 0.001f && n < SR){
      v = env.generate();
      ++n;
    }
    CHECK(abs(n - 0.2f * SR) <= 1);
    while(!env.isIdle() && n < 2 * SR){
      v = env.generate();
      ++n;
    }
    CHECK(env.isIdle());
    CHECK_EQUAL(env.getLevel(), 0.0f);
    // idles below -100 dB re 1: from sustain 0.25 that is 0.2 s log(0.25 / 1e-5) / log(1000)
    CHECK(abs(n - 0.2 * SR * log(0.25 / 1e-5) / log(1000.0)) <= 2);
    CHECK_EQUAL(env.generate(), 0.0f);
  }

  void testRcGates(){
    TEST("RcEnvelope gates: delay, release mid-attack, re-attack from the release, trigger");
    RcEnvelope env(SR);
    env.setAttack(0.01f);
    env.setDecay(0.05f);
    env.setSustain(0.5f);
    env.setRelease(0.05f);
    env.gate(true, 10);
    for(int i = 0; i < 10; ++i)
      CHECK_EQUAL(env.generate(), 0.0f);
    CHECK(env.generate() > 0.0f);
    for(int i = 0; i < 100; ++i)
      env.generate();
    float mid = env.getLevel();
    CHECK(mid > 0 && mid < 1);
    env.gate(false);
    CHECK(env.generate() < mid); // releases from inside the attack
    for(int i = 0; i < 1000; ++i)
      env.generate();
    float low = env.getLevel();
    CHECK(low > 0);
    env.gate(true);
    float first = env.generate();
    CHECK(first > low && first < 0.1f); // attacks from where the release got to
    int n = 1;
    while(env.getStage() == RcEnvelope::kAttack){
      env.generate();
      ++n;
    }
    CHECK(n < 0.01f * SR);
    // a gate already on is ignored, unless regate is set
    for(int i = 0; i < SR; ++i)
      env.generate();
    env.gate(true);
    env.generate();
    CHECK_EQUAL(env.getStage(), RcEnvelope::kSustain);
    env.setRegate(true);
    env.gate(true);
    env.generate();
    CHECK_EQUAL(env.getStage(), RcEnvelope::kAttack);
    // trigger: attack, decay, then release with no gate off
    RcEnvelope trig(SR);
    trig.setAttack(0.001f);
    trig.setDecay(0.01f);
    trig.setSustain(0.5f);
    trig.setRelease(0.01f);
    trig.trigger();
    bool decayed = false;
    int i = 0;
    for(; i < SR && (i == 0 || !trig.isIdle()); ++i){
      trig.generate();
      decayed = decayed || trig.getStage() == RcEnvelope::kDecay;
      CHECK(trig.getStage() != RcEnvelope::kSustain);
    }
    CHECK(decayed);
    CHECK(trig.isIdle());
    CHECK(i < 0.05f * SR);
    // process() multiplies
    RcEnvelope a(SR), b(SR);
    a.gate(true);
    b.gate(true);
    FloatArray in = FloatArray::create(BLOCK);
    FloatArray out = FloatArray::create(BLOCK);
    in.setAll(0.5f);
    a.process(in, out);
    CHECK_EQUAL(out[BLOCK - 1], 0.5f * [&]{ float v = 0; for(int k = 0; k < BLOCK; ++k) v = b.generate(); return v; }());
    FloatArray::destroy(in);
    FloatArray::destroy(out);
  }

  void testHot(){
    TEST("RcEnvelope: hot input at extreme settings, finite and bounded");
    // times, sustains and overshoots of +-1e30, 0 and 1e-30 (clamped to their ranges), random gates and triggers,
    // audio up to 1e6: the level stays within [0, 1], so the output within the input's peak
    const float E[] = {1e30f, -1e30f, 0, 1e-30f, 0.01f, 1.5f};
    RcEnvelope* env = RcEnvelope::create(SR);
    FloatArray in = FloatArray::create(BLOCK);
    FloatArray out = FloatArray::create(BLOCK);
    bool ok = true;
    for(int e = 0; e < 216; ++e){
      env->setAttack(E[e % 6]);
      env->setDecay(E[(e / 6) % 6]);
      env->setRelease(E[(e / 36) % 6]);
      env->setSustain(E[(e + 1) % 6]);
      env->setOvershoot(E[(e + 2) % 6]);
      env->setRegate(e & 1);
      for(int b = 0; b < 12; ++b){
        if(b % 4 == 0)
          (e & 2) ? env->trigger(b % 8 == 0, b) : env->gate(b % 8 == 0, b);
        for(int i = 0; i < BLOCK; ++i)
          in[i] = hotSample(1e6f);
        env->process(in, out);
        ok = ok && boundedSamples(out, BLOCK, 1e6f) && env->getLevel() >= 0 && fabs_below(env->getLevel(), 1.0001f);
      }
    }
    // 3 s of gates at the shortest times
    env->setAttack(0);
    env->setDecay(0);
    env->setRelease(0);
    env->setOvershoot(1.001f);
    for(int b = 0; b < 3 * SR / BLOCK; ++b){
      env->gate(b % 3 != 0, b % BLOCK);
      for(int i = 0; i < BLOCK; ++i)
        in[i] = hotSample(1e6f);
      env->process(in, out);
      ok = ok && boundedSamples(out, BLOCK, 1e6f);
    }
    CHECK(ok);
    FloatArray::destroy(in);
    FloatArray::destroy(out);
    RcEnvelope::destroy(env);
  }
};
