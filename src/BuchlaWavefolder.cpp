#include "BuchlaWavefolder.h"

BuchlaWavefolder::BuchlaWavefolder(float sampleRate){
  setSampleRate(sampleRate);
  reset();
}

void BuchlaWavefolder::setSampleRate(float sr){
  sampleRate = sr;
  float g = tanf((float)M_PI * TONE_HZ / (sr * oversample));
  toneG = g / (1.0f + g);
}

void BuchlaWavefolder::setOversample(int n){
  n = n == 2 ? 2 : 1;
  if(n != oversample){
    oversample = n;
    setSampleRate(sampleRate);
    reset();
  }
}

void BuchlaWavefolder::reset(){
  v1 = v2 = 0.0f;
  toneState = 0.0f;
  for(int i = 0; i < 2 * UP_LEN; ++i)
    upRing[i] = 0.0f;
  for(int i = 0; i < 2 * DOWN_LEN; ++i)
    downRing[i] = 0.0f;
  upPos = downPos = 0;
}

BuchlaWavefolder* BuchlaWavefolder::create(float sampleRate){
  return new BuchlaWavefolder(sampleRate);
}

void BuchlaWavefolder::destroy(BuchlaWavefolder* obj){
  delete obj;
}

// The block loops are out of line, one call a block: with the oversample
// branch and the two loops inlined into a caller's loop, or the branch
// taken in each sample's call, a design's voices running the folder at
// the rate cost about 2 % more on the host while the core's other thread
// was busy than with the at-rate loop alone.
__attribute__((noinline)) void BuchlaWavefolder::processBlock(const float* input, float* output, float d, size_t len){
  if(oversample == 2){
    for(size_t i = 0; i < len; ++i)
      output[i] = processTwice(d * input[i]);
  }else{
    for(size_t i = 0; i < len; ++i)
      output[i] = processAtRate(d * input[i]);
  }
}

__attribute__((noinline)) void BuchlaWavefolder::processBlock(const float* input, float* output, const float* driveIn, size_t len){
  if(oversample == 2){
    for(size_t i = 0; i < len; ++i)
      output[i] = processTwice(driveIn[i] * input[i]);
  }else{
    for(size_t i = 0; i < len; ++i)
      output[i] = processAtRate(driveIn[i] * input[i]);
  }
}

void BuchlaWavefolder::push(float* ring, int len, int& pos, float v){
  pos = pos == 0 ? len - 1 : pos - 1;
  ring[pos] = ring[pos + len] = v;
}

// out of line, so the block loops at the rate are as they would be
// without it
__attribute__((noinline)) float BuchlaWavefolder::processTwice(float v){
  push(upRing, UP_LEN, upPos, v);
  // x[n - k] at u[k]; the new samples fall midway between x[n - HB_TAPS]
  // and x[n - HB_TAPS + 1], then on x[n - HB_TAPS + 1]
  const float* u = upRing + upPos;
  float mid = 0.0f;
  for(int k = 0; k < HB_TAPS; ++k)
    mid += HB[k] * (u[HB_TAPS - 1 - k] + u[HB_TAPS + k]);
  push(downRing, DOWN_LEN, downPos, processAtRate(2.0f * mid));
  push(downRing, DOWN_LEN, downPos, processAtRate(u[HB_TAPS - 1]));
  // y[m - k] at d[k], m the newest at twice the rate; centred on d[2 HB_TAPS - 1]
  const float* d = downRing + downPos;
  float y = 0.5f * d[2 * HB_TAPS - 1];
  for(int k = 0; k < HB_TAPS; ++k)
    y += HB[k] * (d[2 * HB_TAPS - 2 - 2 * k] + d[2 * HB_TAPS + 2 * k]);
  return y;
}

// out of line: one copy for the block loops and processTwice, which GCC
// would otherwise inline into some of them
__attribute__((noinline)) float BuchlaWavefolder::processAtRate(float v){
  // the plain map is the mean over no length: one foldMean in the code
  float y = OUTPUT_GAIN * (adaa && order == 2 ? foldMean2(v, v1, v2) : foldMean(v, adaa ? v1 : v));
  v2 = v1;
  v1 = v;
  if(tone){
    float u = toneG * (y - toneState);
    y = u + toneState;
    toneState = y + u;
  }
  return y;
}
