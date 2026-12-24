#include "LowPassGate.h"

LowPassGate::LowPassGate(float sr): sr(sr), network(sr) {
  setRange(30, 16000);
  setCurrentMap(0.4f, 0.1f);
  updateTimes();
  setQ(M_SQRT1_2);
  reset();
}

void LowPassGate::setSampleRate(float value){
  sr = value;
  setRange(fmin, fmax);
  updateTimes();
  setPingTime(pingMs);
  network.setSampleRate(sr);
}

void LowPassGate::setMode(Mode m){
  if(m != mode){
    mode = m;
    updateDamping();
    s1 = s2 = 0;
    if(circuit)
      resetNetwork();
  }
}

void LowPassGate::setCircuit(bool on){
  if(on != circuit){
    circuit = on;
    s1 = s2 = 0;
    if(on)
      resetNetwork();
  }
}

void LowPassGate::setCurrentMap(float knee, float level){
  currentKnee = std::min(std::max(knee, 0.01f), 0.99f);
  currentLevel = std::min(std::max(level, 0.001f), 1.0f);
  lowSlope = currentLevel / currentKnee;
  highSlope = (1.0f - currentLevel) / (1.0f - currentKnee);
}

void LowPassGate::setRange(float lo, float hi){
  float top = MAX_CUTOFF_RATIO * sr;
  fmin = std::min(std::max(lo, MIN_CUTOFF), top);
  fmax = std::min(std::max(hi, fmin), top);
  w0 = (float)M_PI * fmin / sr;
  wspan = (float)M_PI * (fmax - fmin) / sr;
}

void LowPassGate::reset(){
  v = 0;
  s1 = s2 = 0;
  pingLeft = 0;
  if(circuit)
    resetNetwork();
}

void LowPassGate::process(const float* input, float* output, size_t len){
  if(circuit){
    for(size_t i = 0; i < len; ++i)
      output[i] = circuitStep(input[i], circuitDrive(control));
    return;
  }
  run(input, output, &control, 0, len);
}

void LowPassGate::process(const float* input, float* output, const float* ctrl, size_t len){
  if(len == 0)
    return;
  if(circuit){
    for(size_t i = 0; i < len; ++i)
      output[i] = circuitStep(input[i], circuitDrive(std::min(std::max(ctrl[i], 0.0f), 1.0f)));
  }else{
    run(input, output, ctrl, 1, len);
  }
  control = std::min(std::max(ctrl[len - 1], 0.0f), 1.0f);
}

LowPassGate* LowPassGate::create(float sr){
  return new LowPassGate(sr);
}

void LowPassGate::destroy(LowPassGate* obj){
  delete obj;
}

void LowPassGate::resetNetwork(){
  network.setColumn(mode == VCA ? LowPassGateCircuit<float>::VCA_COLUMN
                    : mode == LOWPASS ? LowPassGateCircuit<float>::LOWPASS_COLUMN
                    : LowPassGateCircuit<float>::BOTH_COLUMN);
  network.setLight(v);
  network.reset();
}

void LowPassGate::updateTimes(){
  attackX = attackMs > 0 ? 1000.0f / (attackMs * sr) : 1.0f;
  decayX = decayMs > 0 ? 1000.0f / (decayMs * sr) : 1.0f;
  setPingTime(pingMs);
}

// The block loop, one call a block: the light, the filter and the ping in
// locals, since through the members the output's stores (which may alias
// them) would have them reloaded and stored every sample. The control is
// ctrl's every inc-th value (inc 0: the held one), clamped to 0..1, the
// larger of it and the ping's level while that lasts; stepped by inc, not
// indexed by inc i, which GCC -O3 would compile twice over. BOTH's VCA is
// a multiply by lv x 1 + 0 (LOWPASS: lv x 0 + 1), not a branch, so the
// two modes share one loop.
__attribute__((noinline, noclone)) void LowPassGate::run(const float* input, float* output, const float* ctrl, size_t inc,
                                                         size_t len){
  float lv = v, f1 = s1, f2 = s2;
  int left = pingLeft;
  const float ax = attackX, dx = decayX, dp = depth, lo = w0, span = wspan, damp = R;
  const float level = pingLevel;
  if(mode == VCA){
    for(size_t i = 0; i < len; ++i, ctrl += inc){
      float c = std::min(std::max(*ctrl, 0.0f), 1.0f);
      if(left > 0){
        --left;
        c = std::max(c, level);
      }
      light(c, lv, ax, dx, dp);
      output[i] = input[i] * lv;
    }
  }else{
    const float vca = mode == BOTH ? 1.0f : 0.0f, flat = 1.0f - vca;
    for(size_t i = 0; i < len; ++i, ctrl += inc){
      float c = std::min(std::max(*ctrl, 0.0f), 1.0f);
      if(left > 0){
        --left;
        c = std::max(c, level);
      }
      light(c, lv, ax, dx, dp);
      // g = p / r, h = 1 / (1 + 2 R g + g^2): with E = r^2 + 2 R p r + p^2
      // and D = 1 / (r E), g = p E D and h = r^3 D
      float p, r;
      tanFraction(lo + span * lv * lv, p, r);
      float E = r * r + 2.0f * damp * p * r + p * p;
      float D = 1.0f / (r * E);
      float g = p * E * D;
      float h = r * r * r * D;
      float hp = (input[i] - (2.0f * damp + g) * f1 - f2) * h;
      float bp = g * hp + f1;
      f1 = g * hp + bp;
      float lp = g * bp + f2;
      f2 = g * bp + lp;
      output[i] = lp * (lv * vca + flat);
    }
  }
  v = lv;
  s1 = f1;
  s2 = f2;
  pingLeft = left;
}
