#include "WindBore.h"
#include <string.h>

void WindBore::guard(float* out, size_t len){
  if(!fabs_below(fabsf(b1) + fabsf(ay1) + fabsf(dcy1) + fabsf(pm1) + fabsf(pressureNow), STATE_LIMIT)){
    reset();
    memset(out, 0, len * sizeof(float));
  }
}

float WindBore::phaseDelayOnePole(float b, float w){
  // -arg((1 - b) / (1 - b e^-jw)) / w
  return atan2f(b * sinf(w), 1 - b * cosf(w)) / w;
}

float WindBore::magnitudeOnePole(float b, float w){
  return (1 - b) / sqrtf(1 - 2 * b * cosf(w) + b * b);
}

float WindBore::brightnessPole(float period) const {
  return expf(-2 * (float)M_PI * exp2f(1 + 7 * brightness) / period);
}

void WindBore::design(){
  period = std::clamp(sr / frequency, minPeriod, maxPeriod);
  bp = brightnessPole(period);
  // the highest pitch the loop reaches: M >= 1 and D >= 0.5 with the
  // loss filter's largest phase delay, b / (1 - b) at DC
  float lowest = 2.0f + bp / (1 - bp);
  if(loopLength(period) < lowest){
    period = excitation == JET ? lowest : 2 * lowest;
    bp = brightnessPole(period);
  }
  float w0 = 2 * (float)M_PI / period;
  lossDelay = phaseDelayOnePole(bp, w0);
  float rest = loopLength(period) - lossDelay;
  int32_t M = std::max((int32_t)floorf(rest - 0.5f), (int32_t)1);
  float D = rest - M;
  eta = sinf(0.5f * w0 * (1 - D)) / sinf(0.5f * w0 * (1 + D));
  loopDelay = M;
  // the jet's chunks read only samples already in its line: at least
  // CHUNK + 2 behind
  jetTarget = std::clamp(jetRatio * period, 2.0f, jet->getMaxDelay(CHUNK) - CHUNK);
  stale = false;
}

void WindBore::refresh(){
  if(stale){
    int32_t M0 = loopDelay;
    float eta0 = eta;
    design();
    if(loopDelay != M0 || eta != eta0)
      warmAllpass();
  }
}

void WindBore::warmAllpass(){
  float g = reflection;
  float x1 = g * bore->read(DelayTime(loopDelay + WARM, 0.0f));
  float y1 = x1;
  for(int32_t k = loopDelay + WARM - 1; k >= loopDelay; --k){
    float x = g * bore->read(DelayTime(k, 0.0f));
    y1 = eta * (x - y1) + x1;
    x1 = x;
  }
  ax1 = x1;
  ay1 = y1;
}

float WindBore::reedRho(float x){
  constexpr float K = REED_KNEE;
  if(x > 1 - K){
    float q = x - (1 - K);
    return q >= 2 * K ? 1.0f : x - q * q * (1 / (4 * K));
  }
  return std::max(x, -1.0f);
}

float WindBore::reedRhoSlope(float x){
  constexpr float K = REED_KNEE;
  if(x > 1 - K){
    float q = x - (1 - K);
    return q >= 2 * K ? 0.0f : 1 - q * (1 / (2 * K));
  }
  return x > -1 ? 1.0f : 0.0f;
}

float WindBore::reedSteadyPressure(float d) const {
  float g = reflection;
  // d = -g u - pm, u = pm + rho d: the loop's DC gain is -g
  return -d * (1 + g * reedRho(reedOffset + reedSlope * d)) / (1 + g);
}

float WindBore::reedGain(float d) const {
  float x = reedOffset + reedSlope * d;
  return reedRho(x) + d * reedSlope * reedRhoSlope(x);
}

float WindBore::boreGain() const {
  return reflection * magnitudeOnePole(bp, 2 * (float)M_PI / period);
}

float WindBore::reedScale() const {
  return REED_FULL * (1 - reedOffset) / -reedSlope;
}

float WindBore::sigma(float x){
  x = std::clamp(x, -1.0f, 1.0f);
  return x - x * x * x * (1.0f / 3);
}

WindBore::WindBore(float sr, DelayLine<NO_INTERPOLATION>* bore, DelayLine<HERMITE_INTERPOLATION>* jet)
  : bore(bore), jet(jet), random(0x5eed), sr(sr) {
  // a reed loop of P / 2 needs P >= 8 for M >= 1 at the allpass's range
  minPeriod = 8;
  // the allpass's warm-up reads WARM samples past the read point
  maxPeriod = bore->getMaxDelay() - 2 - WARM;
  dcR = expf(-2 * (float)M_PI * 10 / sr);
  mk = 1 - expf(-2 * (float)M_PI * MEAN_CUTOFF / sr);
  design();
  jetNow = jetTarget;
}

float WindBore::getLoopGain(float p){
  refresh();
  float h = boreGain();
  if(excitation != REED){
    float x = jetOffset;
    float c = p * JET_GAIN * (1 - x * x);
    // the jet's term at w0 is turned by w0 Nj; at Nj = P / 2 it adds to ke
    float ph = 2 * (float)M_PI * jetTarget / period;
    float re = JET_REFLECTION - c * cosf(ph), im = c * sinf(ph);
    return h * sqrtf(re * re + im * im);
  }
  // the steady pressure difference d0: the steady pressure falls as d
  // rises (its slope is -(1 + g J) / (1 + g), J >= 0), and is at least
  // -d / (1 + g), so d0 is in [-(1 + g) pm, 0]
  float pm = p * reedScale();
  float lo = -(1 + reflection) * pm, hi = 0;
  for(int k = 0; k < 40; ++k){
    float mid = 0.5f * (lo + hi);
    if(reedSteadyPressure(mid) > pm)
      lo = mid;
    else
      hi = mid;
  }
  return h * reedGain(0.5f * (lo + hi));
}

float WindBore::getThreshold(){
  refresh();
  float h = boreGain();
  if(excitation != REED){
    float x = jetOffset;
    if(!(h > 0))
      return NEVER;
    return std::min((1 / h - JET_REFLECTION) / (JET_GAIN * (1 - x * x)), NEVER);
  }
  // J rises from offset at d = 0 as d falls, to its peak in the knee, and
  // ends at 1 where the reed is shut: the first d below 0 with h J = 1
  float shut = (1 + REED_KNEE - reedOffset) / reedSlope;
  const int steps = 64;
  float prev = 0;
  for(int k = 1; k <= steps; ++k){
    float d = shut * (float)k / steps;
    if(h * reedGain(d) >= 1){
      float lo = d, hi = prev;
      for(int i = 0; i < 30; ++i){
        float mid = 0.5f * (lo + hi);
        if(h * reedGain(mid) >= 1)
          lo = mid;
        else
          hi = mid;
      }
      return reedSteadyPressure(0.5f * (lo + hi)) / reedScale();
    }
    prev = d;
  }
  return NEVER;
}

float WindBore::getClosingPressure(){
  if(excitation != REED)
    return NEVER;
  // rho = 1 there, so the steady pressure is -d
  return -(1 + REED_KNEE - reedOffset) / reedSlope / reedScale();
}

void WindBore::reset(){
  bore->clear();
  jet->clear();
  b1 = ax1 = ay1 = dcx1 = dcy1 = pm1 = 0;
  pressureNow = 0;
  refresh();
  jetNow = jetTarget;
}

void WindBore::process(const float* pressure, const float* noise, float* out, size_t len){
  float* const out0 = out;
  const size_t len0 = len;
  refresh();
  const float g = reflection, eta = this->eta, bp = this->bp;
  const float dcR = this->dcR, nl = noiseLevel;
  const bool reed = excitation == REED;
  // the jet's returning wave, r = s t
  const float s = excitation == CLOSED_JET ? -1.0f : 1.0f;
  const float off = reedOffset, slope = reedSlope;
  const float pmScale = reed ? reedScale() : 1.0f;
  const float outGain = reed ? REED_OUTPUT : excitation == JET ? JET_OUTPUT : CLOSED_JET_OUTPUT;
  const float joff = jetOffset, jetMean = sigma(jetOffset);
  float b1 = this->b1, ax1 = this->ax1, ay1 = this->ay1;
  float dcx1 = this->dcx1, dcy1 = this->dcy1;
  float p = pressureNow, pm1 = this->pm1;
  const float mk = this->mk;
  const float pStep = pressure ? 0.0f : (this->pressure - p) / (float)len;
  const float jStep = (jetTarget - jetNow) / (float)len;
  while(len){
    // a chunk no longer than the loop delay reads only samples already in
    // the line, so the line is read and written a chunk at a time; the
    // same for the jet
    size_t n = std::min(std::min(len, CHUNK), (size_t)loopDelay);
    if(!reed)
      n = std::min(n, (size_t)std::max(std::min(jetNow, jetTarget) - 1, 1.0f));
    bore->read(delayed, n, DelayTime(loopDelay - (int32_t)n, 0.0f));
    if(!reed){
      float j1 = jetNow + jStep * (float)n;
      jet->read(jetOut, n, DelayTime(jetNow - (float)n), DelayTime(j1 - (float)n));
      jetNow = j1;
    }
    for(size_t i = 0; i < n; ++i){
      float x = g * delayed[i];
      float t = eta * (x - ay1) + ax1;
      ax1 = x;
      ay1 = t;
      if(pressure)
        p = pressure[i];
      else
        p += pStep;
      float pe = p * (1 + nl * (noise ? noise[i] : random.nextBipolar()));
      float u;
      if(reed){
        float pm = pmScale * pe;
        float d = -t - pm;
        u = pm + reedRho(off + slope * d) * d;
      }else{
        float r = s * t;
        jetIn[i] = r;
        pm1 += mk * (p - pm1);
        u = JET_REFLECTION * r - pe * sigma(JET_GAIN * jetOut[i] + joff) + pm1 * jetMean;
      }
      u += GUARD;
      b1 = u + bp * (b1 - u);
      delayed[i] = b1;
      dcy1 = t - dcx1 + dcR * dcy1;
      dcx1 = t;
      out[i] = outGain * dcy1;
    }
    bore->write(delayed, n);
    if(!reed)
      jet->write(jetIn, n);
    if(pressure)
      pressure += n;
    if(noise)
      noise += n;
    out += n;
    len -= n;
  }
  if(fabsf(dcy1) < 1e-20f)
    dcy1 = 0;
  pressureNow = p;
  this->pm1 = pm1;
  this->b1 = b1;
  this->ax1 = ax1;
  this->ay1 = ay1;
  this->dcx1 = dcx1;
  this->dcy1 = dcy1;
  guard(out0, len0);
}

WindBore* WindBore::create(float sr, float minFrequency){
  size_t n = (size_t)ceilf(sr / std::max(minFrequency, 1.0f)) + 8 + WARM;
  DelayLine<NO_INTERPOLATION>* bore = DelayLine<NO_INTERPOLATION>::create(n);
  DelayLine<HERMITE_INTERPOLATION>* jet = DelayLine<HERMITE_INTERPOLATION>::create(n + 2 * CHUNK + 4);
  return new WindBore(sr, bore, jet);
}

void WindBore::destroy(WindBore* obj){
  DelayLine<NO_INTERPOLATION>::destroy(obj->bore);
  DelayLine<HERMITE_INTERPOLATION>::destroy(obj->jet);
  delete obj;
}
