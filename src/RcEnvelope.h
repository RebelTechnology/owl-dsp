#ifndef __RcEnvelope_h__
#define __RcEnvelope_h__

#include "owlmath.h"
#include "FloatArray.h"
#include "Envelope.h"

/**
 * ADSR envelope with analog RC curves: each stage is a capacitor charging
 * towards a target through a resistor, a one-pole step per sample.
 *
 * - Attack charges towards the overshoot target (above 1) and ends when it
 *   reaches 1, so its curve is the start of an exponential: nearly linear
 *   for a high target, more rounded as the target nears 1. The attack time
 *   is from 0 to 1; an attack from a higher level is shorter.
 * - Decay falls towards the sustain level; its time is to within 1/1000
 *   (-60 dB) of the distance from 1 to the sustain level.
 * - Release falls towards 0; its time is to fall by 60 dB from any level.
 *   Below IDLE_LEVEL the level snaps to 0 and the envelope idles.
 *
 * A gate on during the release (or a re-gate) attacks from the current
 * level, as an analog envelope does. trigger() plays attack, decay and then
 * release without a gate off.
 */
class RcEnvelope : public Envelope {
public:
  static constexpr float DEFAULT_OVERSHOOT = 1.5f;
  static constexpr float IDLE_LEVEL = 1e-5f; // -100 dB
  // ln(1000): the stage times are to -60 dB
  static constexpr float LN_1000 = 6.907755279f;
  enum Stage { kAttack, kDecay, kSustain, kRelease, kIdle };
private:
  float sr;
  float attackTime, decayTime, releaseTime;
  float sustain, overshoot;
  // the per-sample factors on the distance to each stage's target
  float attackKeep, decayKeep, releaseKeep;
  float level;
  // level - sustain in the decay and sustain stages, kept on its own so
  // that it decays all the way rather than stalling at float rounding
  float offset;
  Stage stage;
  bool gateState, triggered, regate;
  int gateDelay;
  // the per-sample factor that shrinks the distance to a target by ratio
  // (lnRatio its log) in seconds; 0, at once, for under a sample
  float keep(float seconds, float lnRatio) const {
    if(seconds * sr <= 1.0f)
      return 0.0f;
    return expf(-lnRatio / (seconds * sr));
  }
  void updateAttack(){
    attackKeep = keep(attackTime, logf(overshoot / (overshoot - 1.0f)));
  }
public:
  RcEnvelope(float sr = 48000)
    : sr(sr), attackTime(0), decayTime(0), releaseTime(0), sustain(1), overshoot(DEFAULT_OVERSHOOT),
      level(0), offset(0), stage(kIdle), gateState(false), triggered(false), regate(false), gateDelay(-1) {
    setAttack(0.01f);
    setDecay(0.1f);
    setRelease(0.1f);
  }
  using Envelope::process;
  using Envelope::trigger;
  using Envelope::gate;
  using SignalGenerator::generate;
  void setSampleRate(float value){
    sr = value;
    setAttack(attackTime);
    setDecay(decayTime);
    setRelease(releaseTime);
  }
  /** Seconds from 0 to 1 */
  void setAttack(float seconds){
    attackTime = std::max(seconds, 0.0f);
    updateAttack();
  }
  /** Seconds from 1 to within -60 dB of the sustain level */
  void setDecay(float seconds){
    decayTime = std::max(seconds, 0.0f);
    decayKeep = keep(decayTime, LN_1000);
  }
  /** Seconds to fall by 60 dB */
  void setRelease(float seconds){
    releaseTime = std::max(seconds, 0.0f);
    releaseKeep = keep(releaseTime, LN_1000);
  }
  /** A change in the decay or sustain stage glides there at the decay rate */
  void setSustain(float value){
    value = std::min(std::max(value, 0.0f), 1.0f);
    offset += sustain - value;
    sustain = value;
  }
  /**
   * The level the attack charges towards, above 1 (clamped to at least
   * 1.001). The attack time stays from 0 to 1.
   */
  void setOvershoot(float target){
    overshoot = std::max(target, 1.001f);
    updateAttack();
  }
  float getOvershoot() const {
    return overshoot;
  }
  /** If set, a gate on while the gate is on restarts the attack */
  void setRegate(bool state){
    regate = state;
  }
  void gate(bool state, int delay){
    if(gateState != state || (state && regate)){
      gateState = state;
      gateDelay = delay;
    }
    triggered = false;
  }
  void trigger(bool state, int delay){
    gate(state, delay);
    triggered = state;
  }
  float getLevel() const {
    return level;
  }
  void setLevel(float value){
    level = value;
    offset = value - sustain;
  }
  Stage getStage() const {
    return stage;
  }
  bool isIdle() const {
    return stage == kIdle;
  }
  OWL_INLINE float generate(){
    if(gateDelay == 0)
      stage = gateState ? kAttack : (stage == kIdle ? kIdle : kRelease);
    if(gateDelay >= 0)
      gateDelay--;
    switch(stage){
    case kAttack:
      level = overshoot - attackKeep * (overshoot - level);
      if(level >= 1.0f){
        level = 1.0f;
        offset = 1.0f - sustain;
        stage = kDecay;
      }
      break;
    case kDecay:
      offset *= decayKeep;
      level = sustain + offset;
      if(offset <= (1.0f - sustain) * (1.0f / 1000)){
        if(triggered){
          gateState = false;
          stage = kRelease;
        }else{
          stage = kSustain;
        }
      }
      break;
    case kSustain:
      offset *= decayKeep;
      level = sustain + offset;
      break;
    case kRelease:
      level *= releaseKeep;
      if(level < IDLE_LEVEL){
        level = 0;
        stage = kIdle;
      }
      break;
    case kIdle:
      break;
    }
    return level;
  }
  void generate(FloatArray output){
    float* out = output.getData();
    size_t len = output.getSize();
    for(size_t i = 0; i < len; ++i)
      out[i] = generate();
  }
  void process(FloatArray input, FloatArray output){
    const float* in = input.getData();
    float* out = output.getData();
    size_t len = std::min(input.getSize(), output.getSize());
    for(size_t i = 0; i < len; ++i)
      out[i] = in[i] * generate();
  }
  static RcEnvelope* create(float sr){
    return new RcEnvelope(sr);
  }
  static void destroy(RcEnvelope* obj){
    delete obj;
  }
};

#endif /* __RcEnvelope_h__ */
