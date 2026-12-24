#include "SpringTank.h"
#include <string.h>

void StretchedAllpassCascade::processWhole(float* io, size_t n){
  if(n == 0)
    return;
  float* c = ring + pos * width;
  float* d = ring + ((pos - 1) & mask) * width;
  // the input's last samples: before the block for the first group, after it in the ring
  float pc = c[0], pd = d[0];
  d[0] = n > 1 ? io[n - 2] : c[0];
  c[0] = io[n - 1];
  size_t m = 0;
  if(whole == 0){
    for(; m + UNIT_GROUP <= sections; m += UNIT_GROUP)
      unitGroup<UNIT_GROUP>(io, n, pc, c + m);
    if(m + 4 <= sections){
      unitGroup<4>(io, n, pc, c + m);
      m += 4;
    }
    if(m + 2 <= sections){
      unitGroup<2>(io, n, pc, c + m);
      m += 2;
    }
    if(m < sections)
      unitGroup<1>(io, n, pc, c + m);
  }else{
    for(; m + TWO_GROUP <= sections; m += TWO_GROUP)
      twoGroup<TWO_GROUP>(io, n, pc, pd, c + m, d + m);
    if(m + 2 <= sections){
      twoGroup<2>(io, n, pc, pd, c + m, d + m);
      m += 2;
    }
    if(m < sections)
      twoGroup<1>(io, n, pc, pd, c + m, d + m);
  }
}

StretchedAllpassCascade::StretchedAllpassCascade(float* ring, float* thiran, size_t sections, size_t slots, size_t maxk):
  sections(sections), width(sections + 1), mask(slots - 1), maxk(maxk),
  ring(ring), thiran(thiran), pos(0), whole(0), eta(0), coefficient(0), stretch(1) {
  clear();
  setStretch(1);
}

void StretchedAllpassCascade::setStretch(float k){
  if(k < 1.5f){
    // D = z^-1: K = 0 and a unit delay, which the Thiran path below
    // gives with eta = 0
    stretch = 1;
    whole = 0;
    eta = 0;
    return;
  }
  k = std::min(k, (float)maxk);
  whole = (size_t)(k - 0.5f);
  float d = k - whole;
  eta = (1 - d) / (1 + d);
  if(fabsf(eta) < 1e-6f)
    eta = 0;
  stretch = k;
}

void StretchedAllpassCascade::clear(){
  memset(ring, 0, (mask + 1) * width * sizeof(float));
  memset(thiran, 0, width * sizeof(float));
}

void StretchedAllpassCascade::process(float* io, size_t n){
  if(eta == 0 && whole < 2){
    processWhole(io, n);
    return;
  }
  const float a = coefficient;
  const size_t w = width;
  float* t = thiran;
  for(size_t i = 0; i < n; ++i){
    pos = (pos + 1) & mask;
    float* now = ring + pos * w;
    // D{s}[n] = Thiran(s[n - K]): it reads s[n - K] and s[n - K - 1]
    const float* r1 = ring + ((pos - whole) & mask) * w;
    const float* r2 = ring + ((pos - whole - 1) & mask) * w;
    float s = io[i];
    now[0] = s;
    float tm;
    if(eta == 0){
      tm = r2[0];
      for(size_t m = 1; m < w; ++m){
        float tn = r2[m];
        s = a * (s - tn) + tm;
        now[m] = s;
        tm = tn;
      }
    }else{
      const float e = eta;
      tm = t[0] = e * (r1[0] - t[0]) + r2[0];
      for(size_t m = 1; m < w; ++m){
        float tn = e * (r1[m] - t[m]) + r2[m];
        t[m] = tn;
        s = a * (s - tn) + tm;
        now[m] = s;
        tm = tn;
      }
    }
    io[i] = s;
  }
}

StretchedAllpassCascade* StretchedAllpassCascade::create(size_t sections, float maxStretch){
  size_t maxk = (size_t)std::max(ceilf(maxStretch), 1.0f);
  // the history reaches s[n - K - 1], K <= maxk - 1 (and K = 0 for k < 1.5)
  size_t slots = 2;
  while(slots < maxk + 1)
    slots <<= 1;
  float* ring = new float[slots * (sections + 1)];
  float* thiran = new float[sections + 1];
  return new StretchedAllpassCascade(ring, thiran, sections, slots, maxk);
}

void StretchedAllpassCascade::destroy(StretchedAllpassCascade* obj){
  delete[] obj->ring;
  delete[] obj->thiran;
  delete obj;
}


float SpringTankResampler::besselI0(float x){
  float sum = 1, term = 1, h = 0.25f * x * x;
  for(int k = 1; k < 50 && term > 1e-9f * sum; ++k){
    term *= h / ((float)k * k);
    sum += term;
  }
  return sum;
}

void SpringTankResampler::design(){
  const int32_t h = HALF * p;
  const float beta = 0.1102f * (80 - 8.7f);
  const float norm = 1 / besselI0(beta);
  float sum = 0;
  for(int32_t k = 0; k <= 2 * h; ++k){
    float x = (float)(k - h) / p; // internal samples
    float u = x / HALF;
    float w = besselI0(beta * sqrtf(std::max(1 - u * u, 0.0f))) * norm;
    float s = k == h ? 1 : sinf((float)M_PI * x) / ((float)M_PI * x);
    kernel[k] = s * w;
    sum += kernel[k];
  }
  for(int32_t k = 0; k <= 2 * h; ++k)
    kernel[k] /= sum;
}

SpringTankResampler::SpringTankResampler(int32_t maxP, size_t inputSize, float* kernel, float* input, float* internal):
  kernel(kernel), input(input), internal(internal), maxP(maxP), p(1), q(1) {
  inputMask = inputSize - 1;
  design();
  reset();
}

void SpringTankResampler::setRatio(float r){
  int32_t bp = p, bq = q;
  float best = 1e9f;
  for(int32_t d = 1; d <= MAX_Q; ++d){
    int32_t n = (int32_t)(r * d + 0.5f);
    if(n < d || n > maxP)
      continue;
    float e = fabsf((float)n / d - r);
    if(e < best){
      best = e;
      bp = n;
      bq = d;
    }
  }
  if(bp != p || bq != q){
    p = bp;
    q = bq;
    design();
    reset();
  }
}

void SpringTankResampler::reset(){
  memset(input, 0, 2 * (inputMask + 1) * sizeof(float));
  memset(internal, 0, 2 * HISTORY * sizeof(float));
  inputPos = 0;
  written = 0;
  newest = (uint32_t)-1;
  downPhase = 0;
  upPhase = p - q;
}

size_t SpringTankResampler::down(const float* in, float* out, size_t n){
  const int32_t h = HALF * p, h2 = 2 * h;
  const size_t size = inputMask + 1;
  const float gain = (float)q;
  size_t m = 0;
  for(size_t i = 0; i < n; ++i){
    inputPos = (inputPos + 1) & inputMask;
    input[inputPos] = input[inputPos + size] = in[i];
    if(downPhase < q){
      // x[-j]: the input j samples before the newest
      const float* x = input + inputPos + size;
      float s0 = 0, s1 = 0;
      if(q == 1){
        // the phase is always 0, and taps k and 2 h - k weigh alike
        const float* y = x - h2;
        int32_t k = 0;
        for(; k + 1 < h; k += 2){
          s0 += kernel[k] * (x[-k] + y[k]);
          s1 += kernel[k + 1] * (x[-k - 1] + y[k + 1]);
        }
        if(k < h)
          s0 += kernel[k] * (x[-k] + y[k]);
        s0 += kernel[h] * x[-h];
      }else{
        int32_t k = downPhase;
        for(; k + q <= h2; k += 2 * q, x -= 2){
          s0 += x[0] * kernel[k];
          s1 += x[-1] * kernel[k + q];
        }
        if(k <= h2)
          s0 += x[0] * kernel[k];
      }
      out[m++] = gain * (s0 + s1);
      downPhase += p;
    }
    downPhase -= q;
  }
  return m;
}

void SpringTankResampler::up(const float* in, size_t m, float* out, size_t n){
  const int32_t h2 = 2 * HALF * p;
  const float gain = (float)p;
  for(size_t j = 0; j < m; ++j){
    size_t w = (written++) & (HISTORY - 1);
    internal[w] = internal[w + HISTORY] = in[j];
  }
  for(size_t i = 0; i < n; ++i){
    upPhase += q;
    while(upPhase >= p){
      upPhase -= p;
      newest++;
    }
    const float* x = internal + (newest & (HISTORY - 1)) + HISTORY;
    float s0 = 0, s1 = 0;
    int32_t k = upPhase;
    for(; k + p <= h2; k += 2 * p, x -= 2){
      s0 += x[0] * kernel[k];
      s1 += x[-1] * kernel[k + p];
    }
    if(k <= h2)
      s0 += x[0] * kernel[k];
    out[i] = gain * (s0 + s1);
  }
}

SpringTankResampler* SpringTankResampler::create(float maxRatio){
  int32_t maxP = (int32_t)ceilf(maxRatio * MAX_Q);
  size_t need = (size_t)(2 * HALF * ceilf(maxRatio)) + 2;
  size_t size = 2;
  while(size < need)
    size <<= 1;
  return new SpringTankResampler(maxP, size, new float[2 * HALF * maxP + 1], new float[2 * size],
                                 new float[2 * HISTORY]);
}

void SpringTankResampler::destroy(SpringTankResampler* obj){
  delete[] obj->kernel;
  delete[] obj->input;
  delete[] obj->internal;
  delete obj;
}


SpringTankSincRead::SpringTankSincRead(float* table, float* h): table(table) {
  const int32_t n = TAPS * PHASES;
  // h((i - TAPS / 2 PHASES) / PHASES), i in [0, TAPS PHASES]
  const float beta = 0.1102f * (60 - 8.7f);
  float i0 = 1, term = 1, b = 0.25f * beta * beta;
  for(int k = 1; k < 50 && term > 1e-9f * i0; ++k){
    term *= b / ((float)k * k);
    i0 += term;
  }
  for(int32_t j = 0; j <= n; ++j){
    float t = (float)(j - n / 2) / PHASES;
    float u = 2 * t / TAPS;
    float x = beta * sqrtf(std::max(1 - u * u, 0.0f));
    float w = 1, e = 1, q = 0.25f * x * x;
    for(int k = 1; k < 50 && e > 1e-9f * w; ++k){
      e *= q / ((float)k * k);
      w += e;
    }
    h[j] = (j == n / 2 ? 1 : sinf((float)M_PI * t) / ((float)M_PI * t)) * w / i0;
  }
  for(int32_t j = 0; j < PHASES; ++j){
    for(int32_t k = 0; k < TAPS; ++k){
      const float* t = h + j + (TAPS - 1 - k) * PHASES;
      table[2 * TAPS * j + k] = t[0];
      table[2 * TAPS * j + TAPS + k] = t[1] - t[0];
    }
  }
}

float SpringTankSincRead::dot(const float* w, const float* data, size_t b, size_t mask){
  float s0 = 0, s1 = 0;
  for(int32_t k = 0; k < TAPS; k += 2){
    s0 += w[k] * data[(b - k) & mask];
    s1 += w[k + 1] * data[(b - k - 1) & mask];
  }
  return s0 + s1;
}

void SpringTankSincRead::read(const DelayLine<NO_INTERPOLATION>& line, float* out, float* near, size_t offset,
                              size_t len, DelayTime begin, DelayTime end) const {
  const float* data = const_cast<DelayLine<NO_INTERPOLATION>&>(line).getData();
  const size_t mask = line.getSize() - 1;
  const float step = end.difference(begin) / len;
  DelayTime d = begin;
  size_t index = line.getWriteIndex() - len;
  for(size_t i = 0; i < len; ++i){
    // the sample at delay D + k weighs h(f - k), k from -3 to 4
    float position = d.fraction * PHASES;
    int32_t j = (int32_t)position;
    float frac = position - j;
    const float* t = table + 2 * TAPS * j;
    float w[TAPS];
    for(int32_t k = 0; k < TAPS; ++k)
      w[k] = t[k] + frac * t[TAPS + k];
    // w[k] weighs the sample at delay D + k + 1 - TAPS / 2
    size_t b = index + i - d.samples + TAPS / 2 - 1;
    out[i] = dot(w, data, b, mask);
    if(near)
      near[i] = dot(w, data, b + offset, mask);
    d.fraction += step;
    d.normalise();
  }
}

SpringTankSincRead* SpringTankSincRead::create(){
  float* h = new float[TAPS * PHASES + 1];
  SpringTankSincRead* obj = new SpringTankSincRead(new float[2 * TAPS * PHASES], h);
  delete[] h;
  return obj;
}

void SpringTankSincRead::destroy(SpringTankSincRead* obj){
  delete[] obj->table;
  delete obj;
}


void SpringTankCrossover::stage(float* io, size_t n, float* s, float sign){
  float x1 = s[0], x2 = s[1], y1 = s[2], y2 = s[3];
  for(size_t i = 0; i < n; ++i){
    float x = io[i];
    float y = G * (x + sign * 2 * x1 + x2) - A2 * y2;
    x2 = x1;
    x1 = x;
    y2 = y1;
    y1 = y;
    io[i] = y;
  }
  s[0] = x1;
  s[1] = x2;
  s[2] = y1;
  s[3] = y2;
}

void SpringTankCrossover::align(){
  // the cascade's group delay at fs / 4: M (1 + a) / (1 - a)
  float t = cascade->getGroupDelay((float)M_PI / 2);
  // its curvature there: tau(pi / 2 + d) = t + kappa d^2
  float c = cascade->getCoefficient();
  float kappa = -4 * c * t / ((1 - c) * (1 - c));
  if(kappa > 0)
    t += SPREAD * sqrtf(kappa);
  size_t base = (cascade->getSections() & 1) ? 0 : 2;
  size_t n = base;
  if(t - 1 > base)
    n = base + 4 * (size_t)((t - 1 - base) / 4);
  n = std::min(n, mask - 2);
  n -= (n - base) & 3;
  delay = n;
  float r = std::max((t - n) / 2, 0.05f);
  e = (r - 1) / (r + 1);
}

SpringTankCrossover::SpringTankCrossover(StretchedAllpassCascade* cascade, float* ring, size_t size):
  cascade(cascade), ring(ring), mask(size - 1), pos(0), delay(0), e(0) {
  cascade->setStretch(2);
  clear();
  align();
}

void SpringTankCrossover::clear(){
  cascade->clear();
  memset(ring, 0, (mask + 1) * sizeof(float));
  memset(lp, 0, sizeof(lp));
  memset(hp, 0, sizeof(hp));
  yb1 = yb2 = 0;
}

void SpringTankCrossover::process(float* io, size_t n){
  float lo[32], hi[32];
  while(n){
    size_t len = std::min(n, (size_t)32);
    memcpy(lo, io, len * sizeof(float));
    memcpy(hi, io, len * sizeof(float));
    stage(lo, len, lp, 1);
    stage(lo, len, lp + 4, 1);
    stage(hi, len, hp, -1);
    stage(hi, len, hp + 4, -1);
    cascade->process(lo, len);
    const float c = e;
    float b1 = yb1, b2 = yb2;
    for(size_t i = 0; i < len; ++i){
      pos = (pos + 1) & mask;
      ring[pos] = hi[i];
      // y = e (x - y[-2]) + x[-2], x the band delayed by N
      float y = c * (ring[(pos - delay) & mask] - b2) + ring[(pos - delay - 2) & mask];
      b2 = b1;
      b1 = y;
      io[i] = lo[i] + y;
    }
    yb1 = b1;
    yb2 = b2;
    io += len;
    n -= len;
  }
}

SpringTankCrossover* SpringTankCrossover::create(size_t sections){
  StretchedAllpassCascade* c = StretchedAllpassCascade::create(std::max(sections / 2, (size_t)1), 2);
  size_t size = 8;
  while(size < sections + 8)
    size <<= 1;
  return new SpringTankCrossover(c, new float[size], size);
}

void SpringTankCrossover::destroy(SpringTankCrossover* obj){
  StretchedAllpassCascade::destroy(obj->cascade);
  delete[] obj->ring;
  delete obj;
}


float SpringTank::fullRateFraction() const {
  float k = sr / (2 * fc), a = low.cascade->getCoefficient();
  float d = period * sr - low.cascade->getSections() * k * (1 - a) / (1 + a);
  if(depth < 1e-3f){
    float f = d - floorf(d);
    return f * (1 - f);
  }
  // from a whole number of samples below, for float precision
  float lo = d - depth;
  float base = floorf(lo);
  return (fractionIntegral(d + depth - base) - fractionIntegral(lo - base)) / (2 * depth);
}

float SpringTank::fractionIntegral(float x){
  float i = floorf(x), f = x - i;
  return i / 6 + f * f * (0.5f - f / 3);
}

void SpringTank::configureDownsampled(){
  // the output tap reads resampler->getLatency() nearer than the loop's
  float shortest = shortestDelay() + resampler->getLatency();
  float maximum = fine->getMaxDelay(CHUNK) - depth - 1;
  float d = period * sr * ratio - low.cascade->getDcDelay();
  if(readLoss){
    // the loss filter's one sample
    d -= 1;
    // a linear read's |H|^2 at fc: 1 - 2 f (1 - f) (1 - cos w)
    float w = 2 * (float)M_PI * fc / sr;
    float h = sqrtf(1 - 2 * fullRateFraction() * (1 - cosf(w)));
    // the filter's |H| at fc (fi / 4): 1 - 2 b
    lossB = (1 - h) / 2;
  }
  low.target = std::min(std::max(d, shortest), maximum);
}

void SpringTank::configureBranch(Branch& b, float seconds, float dcDelay){
  float maximum = b.line->getMaxDelay(CHUNK) - depth - 1;
  float d = seconds * sr - dcDelay;
  b.target = std::min(std::max(d, shortestDelay()), maximum);
}

void SpringTank::configureLowpass(){
  const float rate = internalLowpass ? sr * ratio : sr;
  for(size_t i = 0; i < LOWPASS_STAGES; ++i){
    // Butterworth: Q = 1 / (2 sin((2i + 1) pi / 16)) for the 8th order
    float q = 1 / (2 * sinf((2 * i + 1) * (float)M_PI / (4 * LOWPASS_STAGES)));
    lowpass->getFilterStage(i).setLowPass(fc, q, rate);
  }
}

void SpringTank::configure(){
  if(resampler)
    configureDownsampled();
  else
    configureBranch(low, period, low.cascade->getDcDelay());
  float g = powf(10.0f, -3 * period / decay);
  low.gain = -g;
  if(high.cascade){
    configureBranch(high, period / HIGH_PERIOD_RATIO,
                    crossover ? crossover->getDcDelay() : high.cascade->getDcDelay());
    high.gain = -powf(10.0f, -3 * HIGH_DECAY * period / HIGH_PERIOD_RATIO / decay);
  }
}

void SpringTank::processBranch(Branch& b, const float* x, float* y, size_t n, SpringTankCrossover* xo){
  // the read ends where the delay is at the end of this chunk
  b.base += glide * (b.target - b.base);
  DelayTime end(b.base + depth * b.lfo->generate());
  DelayTime begin(b.delay.samples - (int32_t)n, b.delay.fraction);
  DelayTime next(end.samples - (int32_t)n, end.fraction);
  b.line->read(y, n, begin, next);
  b.delay = end;
  float u[CHUNK];
  const float g = b.gain;
  for(size_t i = 0; i < n; ++i)
    u[i] = x[i] + g * y[i];
  if(xo)
    xo->process(u, n);
  else
    b.cascade->process(u, n);
  b.line->write(u, n);
}

void SpringTank::processDownsampled(const float* x, float* y, size_t m){
  Branch& b = low;
  b.base += glide * (b.target - b.base);
  DelayTime end(b.base + depth * ratio * b.lfo->generate());
  if(m){
    const int32_t tap = resampler->getLatency();
    DelayTime begin(b.delay.samples - (int32_t)m, b.delay.fraction);
    DelayTime next(end.samples - (int32_t)m, end.fraction);
    float v[CHUNK];
    sinc->read(*fine, v, y, tap, m, begin, next);
    const float g = b.gain;
    for(size_t i = 0; i < m; ++i)
      v[i] = x[i] + g * v[i];
    b.cascade->process(v, m);
    if(readLoss){
      const float c = lossB, c1 = 1 - 2 * lossB;
      float s1 = loss1, s2 = loss2;
      for(size_t i = 0; i < m; ++i){
        float s = v[i];
        v[i] = c * (s + s2) + c1 * s1;
        s2 = s1;
        s1 = s;
      }
      loss1 = s1;
      loss2 = s2;
    }
    fine->write(v, m);
  }
  b.delay = end;
}

SpringTank::SpringTank(float sr, StretchedAllpassCascade* lowCascade, Line* lowLine,
                       StretchedAllpassCascade* highCascade, Line* highLine, BiquadFilter* lowpass,
                       SpringTankResampler* resampler, FineLine* fine,
                       SpringTankSincRead* sinc, float minFc,
                       SpringTankCrossover* crossover):
  sr(sr), lowpass(lowpass), fc(4300), period(0.056f), decay(2), drip(0),
  highLevel(0.0316f), depth(8 * sr / 48000), rate(100), dripLp(0), lfoChunk(0),
  resampler(resampler), fine(fine), sinc(sinc), ratio(1), minFc(minFc),
  readLoss(false), lossB(0), loss1(0), loss2(0), crossover(crossover), internalLowpass(false) {
  if(crossover)
    highCascade = crossover->getCascade();
  if(resampler)
    lowCascade->setStretch(2);
  low.cascade = lowCascade;
  low.line = lowLine;
  low.lfo = RandomLFO::create(sr / CHUNK, 1);
  high.cascade = highCascade;
  high.line = highLine;
  high.lfo = highCascade ? RandomLFO::create(sr / CHUNK, 2) : NULL;
  low.cascade->setCoefficient(0.75f);
  if(crossover){
    crossover->setCoefficient(-0.6f);
  }else if(high.cascade){
    high.cascade->setCoefficient(-0.6f);
    high.cascade->setStretch(1);
  }
  dripCoefficient = 1 - expf(-2 * (float)M_PI * DRIP_HZ / sr);
  glide = 1 - expf(-(float)CHUNK / (GLIDE * sr));
  setFc(fc);
  reset();
}

void SpringTank::setFc(float hz){
  if(resampler){
    hz = std::min(std::max(hz, minFc), sr * MAX_RATIO / 4);
    resampler->setRatio(sr / (4 * hz));
    ratio = resampler->getRatio();
    fc = sr * ratio / 4;
  }else{
    // a stretch of at least 1.5 (setStretch() takes one below it as 1, fc at Nyquist)
    hz = hz > 1.0f ? std::min(hz, sr / 3) : 1.0f;
    low.cascade->setStretch(sr / (2 * hz));
    fc = sr / (2 * low.cascade->getStretch());
  }
  configureLowpass();
  configure();
}

void SpringTank::setHighDispersion(float a){
  if(crossover){
    crossover->setCoefficient(a);
    configure();
  }else if(high.cascade){
    high.cascade->setCoefficient(a);
    configure();
  }
}

void SpringTank::setModulation(float samples, float hz){
  depth = std::max(std::min(samples, (float)CHUNK), 0.0f);
  rate = hz;
  lfoChunk = 0;
  configure();
}

void SpringTank::setReadLoss(bool on){
  if(on != readLoss){
    readLoss = on;
    loss1 = loss2 = 0;
    configure();
  }
}

void SpringTank::setInternalLowpass(bool on){
  if(resampler && on != internalLowpass){
    internalLowpass = on;
    configureLowpass();
    FloatArray s = lowpass->getState();
    memset(s.getData(), 0, s.getSize() * sizeof(float));
  }
}

void SpringTank::reset(){
  low.cascade->clear();
  if(resampler){
    resampler->reset();
    fine->clear();
  }else{
    low.line->clear();
  }
  low.base = low.target;
  low.delay = DelayTime(low.base);
  loss1 = loss2 = 0;
  if(high.cascade){
    if(crossover)
      crossover->clear();
    else
      high.cascade->clear();
    high.line->clear();
    high.base = high.target;
    high.delay = DelayTime(high.base);
  }
  FloatArray s = lowpass->getState();
  memset(s.getData(), 0, s.getSize() * sizeof(float));
  dripLp = 0;
}

void SpringTank::process(const float* in, float* out, size_t len){
  float x[CHUNK], yl[CHUNK], yh[CHUNK];
  while(len){
    size_t n = std::min(len, CHUNK);
    if(n != lfoChunk){
      // one knot step per chunk: scale the rate to the chunk length
      low.lfo->setFrequency(rate * n / CHUNK);
      if(high.lfo)
        high.lfo->setFrequency(rate * n / CHUNK);
      lfoChunk = n;
    }
    const float emphasis = 3 * drip;
    const float drive = 0.25f + 3.75f * drip;
    const float undrive = 1 / drive;
    const float c = dripCoefficient;
    for(size_t i = 0; i < n; ++i){
      dripLp += c * (in[i] - dripLp);
      float v = drive * (in[i] + emphasis * (in[i] - dripLp));
      // cubic soft clip: unity slope at 0, 1 from 1.5 up
      v = std::min(std::max(v, -1.5f), 1.5f);
      v -= (4.0f / 27) * v * v * v;
      x[i] = v * undrive;
    }
    if(resampler){
      float xi[CHUNK], yi[CHUNK];
      size_t m = resampler->down(x, xi, n);
      processDownsampled(xi, yi, m);
      if(internalLowpass)
        lowpass->process(yi, yi, m);
      resampler->up(yi, m, yl, n);
      if(!internalLowpass)
        lowpass->process(yl, yl, n);
    }else{
      processBranch(low, x, yl, n);
      lowpass->process(yl, yl, n);
    }
    if(high.cascade){
      processBranch(high, x, yh, n, crossover);
      const float h = highLevel;
      for(size_t i = 0; i < n; ++i)
        out[i] = yl[i] + h * yh[i];
    }else{
      memcpy(out, yl, n * sizeof(float));
    }
    in += n;
    out += n;
    len -= n;
  }
}

SpringTank* SpringTank::create(float sr, size_t lowSections, size_t highSections,
                               float minFc, float maxPeriod, bool crossover){
  StretchedAllpassCascade* lc = StretchedAllpassCascade::create(lowSections, sr / (2 * minFc));
  StretchedAllpassCascade* hc = NULL;
  SpringTankCrossover* xo = NULL;
  createHigh(highSections, crossover, hc, xo);
  BiquadFilter* lp = BiquadFilter::create(sr, LOWPASS_STAGES);
  // room for the shortest delay (2 CHUNK), the modulation depth and a block read
  size_t extra = 4 * CHUNK + 8;
  maxPeriod = std::max(maxPeriod, 0.0f);
  Line* ll = Line::create((size_t)(maxPeriod * sr) + extra);
  Line* hl = highSections ? Line::create((size_t)(maxPeriod * sr / HIGH_PERIOD_RATIO) + extra) : NULL;
  return new SpringTank(sr, lc, ll, hc, hl, lp, NULL, NULL, NULL, 2000, xo);
}

SpringTank* SpringTank::createDownsampled(float sr, size_t lowSections, size_t highSections,
                                          float minFc, float maxPeriod,
                                          bool crossover){
  minFc = std::min(std::max(minFc, sr / 64), sr * MAX_RATIO / 4);
  StretchedAllpassCascade* lc = StretchedAllpassCascade::create(lowSections, 2);
  StretchedAllpassCascade* hc = NULL;
  SpringTankCrossover* xo = NULL;
  createHigh(highSections, crossover, hc, xo);
  SpringTankResampler* rs = SpringTankResampler::create(sr / (4 * minFc));
  BiquadFilter* lp = BiquadFilter::create(sr, LOWPASS_STAGES);
  // room for the shortest delay (2 CHUNK), the modulation depth and a block read
  size_t extra = 4 * CHUNK + 8;
  maxPeriod = std::max(maxPeriod, 0.0f);
  FineLine* fl = FineLine::create((size_t)(maxPeriod * sr * MAX_RATIO) + extra + SpringTankResampler::HALF * 2);
  Line* hl = highSections ? Line::create((size_t)(maxPeriod * sr / HIGH_PERIOD_RATIO) + extra) : NULL;
  return new SpringTank(sr, lc, NULL, hc, hl, lp, rs, fl, SpringTankSincRead::create(), minFc, xo);
}

void SpringTank::createHigh(size_t sections, bool crossover, StretchedAllpassCascade*& hc,
                            SpringTankCrossover*& xo){
  if(sections && crossover)
    xo = SpringTankCrossover::create(sections);
  else if(sections)
    hc = StretchedAllpassCascade::create(sections, 1);
}

void SpringTank::destroy(SpringTank* obj){
  StretchedAllpassCascade::destroy(obj->low.cascade);
  if(obj->resampler){
    SpringTankResampler::destroy(obj->resampler);
    FineLine::destroy(obj->fine);
    SpringTankSincRead::destroy(obj->sinc);
  }else{
    Line::destroy(obj->low.line);
  }
  RandomLFO::destroy(obj->low.lfo);
  if(obj->high.cascade){
    if(obj->crossover)
      SpringTankCrossover::destroy(obj->crossover);
    else
      StretchedAllpassCascade::destroy(obj->high.cascade);
    Line::destroy(obj->high.line);
    RandomLFO::destroy(obj->high.lfo);
  }
  BiquadFilter::destroy(obj->lowpass);
  delete obj;
}
