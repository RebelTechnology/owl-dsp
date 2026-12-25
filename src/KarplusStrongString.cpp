#include "KarplusStrongString.h"
#include <string.h>

void KarplusStrongString::Rest::zero(float* d, int32_t size, int32_t s0, int32_t s1){
  if(s0 > s1)
    return;
  size_t i = (start - 1 - (size_t)s1) & (size_t)(size - 1);
  size_t n = (size_t)(s1 - s0 + 1);
  size_t m = std::min(n, (size_t)size - i);
  memset(d + i, 0, m * sizeof(float));
  if(n > m)
    memset(d, 0, (n - m) * sizeof(float));
}

__attribute__((noinline)) void KarplusStrongString::Rest::cover(float* d, int32_t size, int32_t s0, int32_t s1){
  int32_t last = size - 1 - written;
  s0 = std::max(s0, (int32_t)0);
  s1 = std::min(s1, last);
  if(s0 > s1)
    return;
  if(lo > hi){
    zero(d, size, s0, s1);
    lo = s0;
    hi = s1;
  }else{
    if(s0 < lo){
      zero(d, size, s0, std::min(lo - 1, last));
      lo = s0;
    }
    if(s1 > hi){
      zero(d, size, hi + 1, s1);
      hi = s1;
    }
  }
  settle(size);
}

float KarplusStrongString::phaseDelayOnePole(float b, float w){
  // -arg((1 - b) / (1 - b e^-jw)) / w
  return atan2f(b * sinf(w), 1 - b * cosf(w)) / w;
}

float KarplusStrongString::phaseDelayTwoPoint(float S, float w){
  return atan2f(S * sinf(w), 1 - S + S * cosf(w)) / w;
}

float KarplusStrongString::groupDelayOnePole(float b, float w){
  float c = cosf(w);
  return (b * c - b * b) / (1 - 2 * b * c + b * b);
}

float KarplusStrongString::groupDelayTwoPoint(float S, float w){
  float c = cosf(w);
  return (S * S + S * (1 - S) * c) / ((1 - S) * (1 - S) + S * S + 2 * S * (1 - S) * c);
}

float KarplusStrongString::groupDelayAllpass(float eta, float w){
  return (1 - eta * eta) / (1 + 2 * eta * cosf(w) + eta * eta);
}

float KarplusStrongString::slopeOnePole(float b, float w){
  return -b * sinf(w) / (1 - 2 * b * cosf(w) + b * b);
}

float KarplusStrongString::slopeTwoPoint(float S, float w){
  return -S * (1 - S) * sinf(w) / ((1 - S) * (1 - S) + S * S + 2 * S * (1 - S) * cosf(w));
}

float KarplusStrongString::magnitudeOnePole(float b, float w){
  return (1 - b) / sqrtf(1 - 2 * b * cosf(w) + b * b);
}

float KarplusStrongString::magnitudeTwoPoint(float S, float w){
  return sqrtf((1 - S) * (1 - S) + S * S + 2 * S * (1 - S) * cosf(w));
}

float KarplusStrongString::brightnessPole(float period) const {
  return expf(-2 * (float)M_PI * exp2f(1 + 8 * brightness) / period);
}

void KarplusStrongString::updateLoop(){
  float S = stretchS();
  // the highest pitch the loop reaches: M >= 1 and D >= 0.5 with the
  // filters' largest delays (S at DC, and b / (1 - b) at DC)
  period = std::clamp(sr / frequency, minPeriod, maxPeriod);
  bp = brightnessPole(period);
  float lowest = 2.0f + S + bp / (1 - bp);
  if(period < lowest){
    period = lowest;
    bp = brightnessPole(period);
  }
  float w0 = 2 * (float)M_PI / period;
  float filters = magnitudeTwoPoint(S, w0) * magnitudeOnePole(bp, w0);
  float slope = slopeTwoPoint(S, w0) + slopeOnePole(bp, w0);
  // wt: where the loop phase is 2 pi; the mode sits there only on the
  // unit circle
  float wt = w0;
  for(int pass = 0; pass < 2; ++pass){
    filterDelay = phaseDelayTwoPoint(S, wt) + phaseDelayOnePole(bp, wt);
    float rest = 2 * (float)M_PI / wt - filterDelay;
    int32_t M = std::max((int32_t)floorf(rest - 0.5f), (int32_t)1);
    float D = rest - M;
    eta = sinf(0.5f * wt * (1 - D)) / sinf(0.5f * wt * (1 + D));
    this->loopDelay = M;
    // the fundamental decays by the loop gain once per loop group delay
    float tau = M + groupDelayTwoPoint(S, w0) + groupDelayOnePole(bp, w0) + groupDelayAllpass(eta, w0);
    float gain = decay > 0 ? powf(10.0f, -3 * tau / (sr * decay)) : 1.0f;
    rho = std::min(gain / filters, MAX_RHO);
    // The mode is at s = sigma + j w with H(e^s) = 1. To first order in
    // s - j wt, d ln H / ds = -tau - j d ln|H| / dw, so a loop losing
    // sigma = ln|H| / tau a sample sits -sigma slope / tau from wt:
    // a falling |H| pulls it flat. Solve the phase there instead.
    // a loop that loses more than 60 dB a pass has no pitch to correct;
    // the floor keeps log(0) (a T60 under a few periods) out of wt
    float sigma = logf(std::max(rho * filters, 1e-3f)) / tau;
    wt = w0 + sigma * slope / tau;
  }
  c0 = 1 - S;
  c1 = S;
  // dynamics lowpass at the fundamental
  lp = expf(-w0);
  updatePick();
}



__attribute__((noinline)) void KarplusStrongString::restBlock(int32_t n){
  // the chunks read from loopDelay - 1 back from the newest sample at the
  // call's start, a sample nearer each sample
  loopRest.reach(line, loopDelay - n, loopDelay - 1, ahead);
  if(comb)
    pickRest.reach(pick, pickDelay.samples - 1 - n, pickDelay.samples + 1, ahead);
  spreadBoth(n, spread);
}

void KarplusStrongString::spreadBoth(int32_t n, int32_t rate){
  if(rate == 0)
    return;
  int32_t z = std::min(n, (int32_t)line->getSize()) * rate;
  loopRest.spread(line, z);
  pickRest.spread(pick, z);
  resting = loopRest.stale || pickRest.stale;
}

__attribute__((noinline)) void KarplusStrongString::restWrote(int32_t n, bool pickToo){
  loopRest.wrote(line, n);
  if(pickToo)
    pickRest.wrote(pick, n);
  resting = loopRest.stale || pickRest.stale;
}

KarplusStrongString::KarplusStrongString(float sr, DelayLine<NO_INTERPOLATION>* line, DelayLine<HERMITE_INTERPOLATION>* pick)
  : line(line), pick(pick), sr(sr) {
  // up to fs / 4: past it the allpass's tuning range runs out
  minPeriod = 4;
  // the allpass's warm-up reads WARM samples past the read point
  maxPeriod = line->getMaxDelay() - 2 - WARM;
  dcR = expf(-2 * (float)M_PI * 5 / sr);
  updateDynamics();
  updateLoop();
}

void KarplusStrongString::reset(){
  line->clear();
  pick->clear();
  loopRest.stale = pickRest.stale = resting = false;
  s1 = b1 = ax1 = ay1 = p1 = l1 = dcx1 = dcy1 = 0;
  burst = 0;
  held = false;
}

void KarplusStrongString::resetSpread(int32_t spread, int32_t tickSpread){
  this->spread = std::clamp(spread, (int32_t)0, (int32_t)64);
  this->tickSpread = std::clamp(tickSpread, (int32_t)0, (int32_t)64);
  ahead = this->spread > 0 || this->tickSpread > 0 ? AHEAD : 0;
  ticks = 0;
  loopRest.begin(line->getWriteIndex());
  pickRest.begin(pick->getWriteIndex());
  resting = true;
  s1 = b1 = ax1 = ay1 = p1 = l1 = dcx1 = dcy1 = 0;
  burst = 0;
  held = false;
}

void KarplusStrongString::guard(float* out, size_t len){
  if(!fabs_below(fabsf(b1) + fabsf(s1) + fabsf(dcy1), STATE_LIMIT)){
    reset();
    memset(out, 0, len * sizeof(float));
  }
}

void KarplusStrongString::process(const float* in, float* out, size_t len){
  float* const out0 = out;
  const size_t len0 = len;
  refresh();
  held = false;
  const int32_t n0 = (int32_t)std::min(len, (size_t)0x40000000);
  if(resting)
    restBlock(n0);
  const float c0 = this->c0, c1 = this->c1, bp = this->bp, eta = this->eta, rho = this->rho;
  const float pp = this->pp, lp = this->lp, ld = this->ld, ll = this->ll;
  const float dcR = this->dcR;
  float s1 = this->s1, b1 = this->b1, ax1 = this->ax1, ay1 = this->ay1;
  float p1 = this->p1, l1 = this->l1, dcx1 = this->dcx1, dcy1 = this->dcy1;
  while(len){
    // a chunk no longer than the loop delay reads only samples already
    // in the line, so the line is read and written a chunk at a time
    size_t n = std::min(std::min(len, CHUNK), (size_t)loopDelay);
    for(size_t i = 0; i < n; ++i){
      float e = in ? in[i] : 0.0f;
      if(burst > 0){
        e += noise();
        burst--;
      }
      p1 = e + pp * (p1 - e);
      excitation[i] = p1;
    }
    if(comb){
      pick->write(excitation, n);
      pick->read(delayed, n, pickDelay);
      for(size_t i = 0; i < n; ++i)
        excitation[i] -= delayed[i];
    }
    line->read(delayed, n, DelayTime(loopDelay - (int32_t)n, 0.0f));
    for(size_t i = 0; i < n; ++i){
      float e = excitation[i];
      l1 = e + lp * (l1 - e);
      e = ld * e + ll * l1;
      float x = rho * delayed[i];
      float t = eta * (x - ay1) + ax1;
      ax1 = x;
      ay1 = t;
      float y = e + t;
      float u = c0 * y + c1 * s1;
      s1 = y;
      b1 = u + bp * (b1 - u);
      excitation[i] = b1;
      dcy1 = y - dcx1 + dcR * dcy1;
      dcx1 = y;
      out[i] = dcy1;
    }
    line->write(excitation, n);
    if(in)
      in += n;
    out += n;
    len -= n;
  }
  this->s1 = s1;
  this->b1 = b1;
  this->ax1 = ax1;
  this->ay1 = ay1;
  this->p1 = p1;
  this->l1 = l1;
  this->dcx1 = dcx1;
  this->dcy1 = dcy1;
  if(resting)
    restWrote(n0, comb);
  guard(out0, len0);
}

KarplusStrongString* KarplusStrongString::create(float sr, float minFrequency){
  size_t n = (size_t)ceilf(sr / std::max(minFrequency, 1.0f)) + 8 + WARM;
  DelayLine<NO_INTERPOLATION>* line = DelayLine<NO_INTERPOLATION>::create(n);
  // half the longest period the rounded-up line allows, read a chunk at a time
  DelayLine<HERMITE_INTERPOLATION>* pick = DelayLine<HERMITE_INTERPOLATION>::create(line->getSize() / 2 + CHUNK + 4);
  return new KarplusStrongString(sr, line, pick);
}

void KarplusStrongString::destroy(KarplusStrongString* obj){
  DelayLine<NO_INTERPOLATION>::destroy(obj->line);
  DelayLine<HERMITE_INTERPOLATION>::destroy(obj->pick);
  delete obj;
}

void KarplusStrongStringBank::reset(){
  for(size_t k = 0; k < count; ++k)
    strings[k]->reset();
}

void KarplusStrongStringBank::process(const float* in, float* out, size_t len){
  while(len){
    size_t n = std::min(len, maxBlock);
    if(in){
      for(size_t i = 0; i < n; ++i)
        feed[i] = coupling * in[i];
    }
    memset(out, 0, n * sizeof(float));
    for(size_t k = 0; k < count; ++k){
      strings[k]->process(in ? feed : nullptr, tmp, n);
      for(size_t i = 0; i < n; ++i)
        out[i] += gain * tmp[i];
    }
    if(in)
      in += n;
    out += n;
    len -= n;
  }
}

KarplusStrongStringBank* KarplusStrongStringBank::create(float sr, size_t count, float minFrequency, size_t maxBlock){
  maxBlock = std::max(maxBlock, (size_t)1);
  KarplusStrongString** strings = new KarplusStrongString*[count];
  for(size_t k = 0; k < count; ++k)
    strings[k] = KarplusStrongString::create(sr, minFrequency);
  return new KarplusStrongStringBank(strings, count, new float[maxBlock], new float[maxBlock], maxBlock);
}

void KarplusStrongStringBank::destroy(KarplusStrongStringBank* obj){
  for(size_t k = 0; k < obj->count; ++k)
    KarplusStrongString::destroy(obj->strings[k]);
  delete[] obj->strings;
  delete[] obj->feed;
  delete[] obj->tmp;
  delete obj;
}
