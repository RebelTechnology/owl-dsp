#include "VelvetNoise.h"

VelvetNoise::Memory VelvetNoise::allocate(float sr, float maxLength, float maxDensity, size_t outputs){
  Memory m;
  m.capacity = (size_t)ceilf(maxLength * maxDensity) + 1;
  m.line = DelayLine<NO_INTERPOLATION>::create((size_t)ceilf(maxLength * sr) + CHUNK + 1);
  m.offsets = new uint32_t[outputs * m.capacity];
  m.gains = new float[outputs * m.capacity];
  m.slots = new uint8_t[outputs * m.capacity];
  m.oldOffsets = new uint32_t[outputs * m.capacity];
  m.oldGains = new float[outputs * m.capacity];
  m.oldSlots = new uint8_t[outputs * m.capacity];
  return m;
}

void VelvetNoise::release(VelvetNoise* obj){
  DelayLine<NO_INTERPOLATION>::destroy(obj->line);
  delete[] obj->offsets;
  delete[] obj->gains;
  delete[] obj->slots;
  delete[] obj->oldOffsets;
  delete[] obj->oldGains;
  delete[] obj->oldSlots;
}

void VelvetNoise::beginDraw(uint32_t* k, float* g, uint8_t* sl){
  drawOffsets = k;
  drawGains = g;
  drawSlots = sl;
  drawTd = sr / density;
  drawSpan = std::max(drawTd - 1.0f, 0.0f);
  drawEnd = length * sr;
  drawCount = std::min((size_t)(drawEnd / drawTd), capacity);
  drawDecay = std::isfinite(t60) ? -6.907755279f / (t60 * sr) : 0.0f; // ln(10^-3)
  drawNormalised = normalised;
  for(size_t c = 0; c < outputs; ++c){
    rng[c].setSeed(seed + (uint32_t)c * 0x9e3779b9u);
    energy[c] = 0.0f;
  }
  drawn = 0;
}

void VelvetNoise::drawTo(size_t n){
  n = std::min(n, drawCount);
  for(size_t c = 0; c < outputs; ++c){
    RandomSource& r = rng[c];
    uint32_t* k = drawOffsets + c * capacity;
    float* g = drawGains + c * capacity;
    uint8_t* sl = drawSlots + c * capacity;
    float e = energy[c];
    for(size_t m = drawn; m < n; ++m){
      float r1 = r.nextFloat();
      uint32_t bits = r.next();
      float r3 = r.nextFloat();
      uint32_t pos = (uint32_t)(m * drawTd + r1 * drawSpan + 0.5f);
      if(m > 0 && pos <= k[m - 1]) // float rounding at large m
        pos = k[m - 1] + 1;
      k[m] = pos;
      float v = expf(drawDecay * (float)pos);
      g[m] = (bits & 0x80000000u) ? v : -v;
      sl[m] = slot((float)pos / drawEnd, r3);
      e += v * v;
    }
    energy[c] = e;
  }
  drawn = std::max(drawn, n);
}

void VelvetNoise::finishDraw(){
  for(size_t c = 0; c < outputs; ++c){
    if(drawNormalised && energy[c] > 0){
      float scale = 1.0f / sqrtf(energy[c]);
      float* g = drawGains + c * capacity;
      for(size_t m = 0; m < drawCount; ++m)
        g[m] *= scale;
    }
  }
}

void VelvetNoise::generate(){
  beginDraw(offsets, gains, slots);
  drawTo(drawCount);
  finishDraw();
  count = drawCount;
}

void VelvetNoise::accumulate(const float* data, size_t mask, size_t first, float g, float* out, size_t len){
  size_t start = first & mask;
  size_t n = std::min(len, mask + 1 - start);
  const float* p = data + start;
  for(size_t i = 0; i < n; ++i)
    out[i] += g * p[i];
  p = data;
  for(size_t i = n; i < len; ++i)
    out[i] += g * p[i - n];
}

void VelvetNoise::sum(const uint32_t* k, const float* g, size_t n, float* out, size_t len) const {
  const float* data = line->getData();
  const size_t mask = line->getSize() - 1;
  const size_t base = line->getWriteIndex() - len;
  memset(out, 0, len * sizeof(float));
  for(size_t m = 0; m < n; ++m)
    accumulate(data, mask, base - k[m], g[m], out, len);
}

void VelvetNoise::render(size_t c, float* out, size_t len){
  sum(offsets + c * capacity, gains + c * capacity, count, out, len);
}

void VelvetNoise::renderFade(size_t c, float* out, size_t len, const float* gin, const float* gout){
  float old[CHUNK];
  sum(offsets + c * capacity, gains + c * capacity, count, out, len);
  sum(oldOffsets + c * capacity, oldGains + c * capacity, oldCount, old, len);
  for(size_t i = 0; i < len; ++i)
    out[i] = gin[i] * out[i] + gout[i] * old[i];
}

void VelvetNoise::update(){
  if(drawing && drawn == 0 && drawElapsed == 0){
    // not begun: draw the newest settings instead, so a block's setters draw once
    const bool c = cut;
    startDraw();
    cut = c;
  }else if(fading || drawing)
    pending = true;
  else if(running)
    startDraw();
  else if(fadeLength == 0)
    generate();
  else
    startFade();
}

void VelvetNoise::startFade(){
  swapTables();
  generate();
  beginFade();
  pending = false;
}

void VelvetNoise::startDraw(){
  beginDraw(oldOffsets, oldGains, oldSlots);
  drawDelay = drawCount > DRAW_AT_ONCE ? drawCount - DRAW_AT_ONCE : 0;
  drawElapsed = 0;
  drawing = true;
  cut = false;
  pending = false;
}

void VelvetNoise::applyDraw(){
  finishDraw();
  swapTables();
  count = drawCount;
  drawing = false;
  if(fadeLength > 0 && !cut)
    beginFade();
  else if(pending)
    startDraw();
  cut = false;
}

void VelvetNoise::endFadeNow(){
  fading = false;
  if(!running){
    settle();
  }else if(drawing || pending){
    startDraw();
    cut = true;
  }
}

void VelvetNoise::ramp(float* gin, float* gout, size_t len) const {
  const float inc = 1.0f / (float)fadeLength;
  for(size_t i = 0; i < len; ++i){
    size_t n = fadePos + i + 1;
    if(n >= fadeLength){
      gin[i] = 1.0f;
      gout[i] = 0.0f;
      continue;
    }
    float t = (float)n * inc;
    if(law == XFADE_EQUAL_POWER){
      gin[i] = quarterSine(t);
      gout[i] = quarterSine(1.0f - t);
    }else if(law == XFADE_EQUAL_GAIN){
      float s = quarterSine(t);
      gin[i] = s * s;
      gout[i] = 1.0f - s * s;
    }else{
      gin[i] = t;
      gout[i] = 1.0f - t;
    }
  }
}

void VelvetNoise::configure(float pulsesPerSecond, float seconds, float t60Seconds){
  density = std::min(std::max(pulsesPerSecond, 1.0f), std::min(maxDensity, 0.5f * sr));
  length = std::min(std::max(seconds, 0.0f), maxLength);
  t60 = t60Seconds > 0 ? t60Seconds : INFINITY;
  update();
}

void VelvetNoise::setFadeLength(size_t samples, CrossfadeLaw fadeLaw){
  if(fading && samples > 0 && samples != fadeLength)
    fadePos = std::min((size_t)(((uint64_t)fadePos * samples + fadeLength / 2) / fadeLength), samples - 1);
  fadeLength = samples;
  nextLaw = fadeLaw;
  if(samples == 0)
    endFadeNow();
}

void VelvetNoise::settle(){
  fading = false;
  if(drawing || pending)
    generate();
  drawing = false;
  pending = false;
  cut = false;
}

void VelvetNoise::process(const float* in, float* const* outs, size_t len, size_t n){
  n = std::min(n, outputs);
  running = true;
  float buf[MAX_OUTPUTS][CHUNK];
  size_t m;
  for(size_t done = 0; done < len; done += m){
    m = std::min(CHUNK, len - done);
    if(drawing){
      if(drawElapsed >= drawDelay){
        drawTo(drawCount);
        applyDraw();
      }else{
        // end the chunk where the table applies, whatever the block length
        m = std::min(m, drawDelay - drawElapsed);
        drawElapsed += m;
        drawTo(DRAW_AT_ONCE + drawElapsed);
      }
    }
    if(fading) // a change waiting for the fade starts at its last sample
      m = std::min(m, fadeLength - fadePos);
    line->write(in + done, m);
    if(fading){
      float gin[CHUNK], gout[CHUNK];
      ramp(gin, gout, m);
      for(size_t c = 0; c < n; ++c)
        renderFade(c, buf[c], m, gin, gout);
      fadePos += m;
      if(fadePos >= fadeLength){
        fading = false;
        if(pending)
          startDraw();
      }
    }else{
      for(size_t c = 0; c < n; ++c)
        render(c, buf[c], m);
    }
    for(size_t c = 0; c < n; ++c)
      memcpy(outs[c] + done, buf[c], m * sizeof(float));
  }
}

VelvetNoise* VelvetNoise::create(float sr, float maxLength, float maxDensity, size_t outputs){
  outputs = clampOutputs(outputs);
  VelvetNoise* obj = new VelvetNoise(sr, maxLength, maxDensity, outputs,
                                     allocate(sr, maxLength, maxDensity, outputs));
  obj->setDensity(maxDensity);
  return obj;
}

void VelvetNoise::destroy(VelvetNoise* obj){
  if(obj){
    release(obj);
    delete obj;
  }
}

DarkVelvet::DarkVelvet(float sr, float maxLength, float maxDensity, size_t outputs, const Memory& m,
                       float (*buses)[CHUNK])
  : VelvetNoise(sr, maxLength, maxDensity, outputs, m), filters(4), bright(12000), dark(1000), spread(0.5f),
    fadeBus(buses) {
  design();
  clearFilters();
}

void DarkVelvet::design(){
  for(size_t j = 0; j < filters; ++j){
    float f = filters > 1 ? bright * powf(dark / bright, (float)j / (filters - 1)) : bright;
    coeff[j] = 1.0f - expf(-2.0f * (float)M_PI * std::min(f, 0.49f * sr) / sr);
  }
}

uint8_t DarkVelvet::slot(float u, float r){
  float v = u * (float)(filters - 1) + spread * (2.0f * r - 1.0f);
  // clamp in float: a large spread would overflow the conversion to int
  v = std::min(std::max(v + 0.5f, 0.0f), (float)(filters - 1));
  return (uint8_t)v;
}

void DarkVelvet::bin(const uint32_t* k, const float* g, const uint8_t* sl, size_t n,
                     float (*bus)[CHUNK], size_t len) const {
  const float* data = line->getData();
  const size_t mask = line->getSize() - 1;
  const size_t base = line->getWriteIndex() - len;
  for(size_t j = 0; j < filters; ++j)
    memset(bus[j], 0, len * sizeof(float));
  for(size_t m = 0; m < n; ++m)
    accumulate(data, mask, base - k[m], g[m], bus[sl[m]], len);
}

void DarkVelvet::render(size_t c, float* out, size_t len){
  float bus[MAX_FILTERS][CHUNK];
  bin(offsets + c * capacity, gains + c * capacity, slots + c * capacity, count, bus, len);
  filter(c, bus, out, len);
}

void DarkVelvet::renderFade(size_t c, float* out, size_t len, const float* gin, const float* gout){
  float bus[MAX_FILTERS][CHUNK];
  bin(offsets + c * capacity, gains + c * capacity, slots + c * capacity, count, bus, len);
  bin(oldOffsets + c * capacity, oldGains + c * capacity, oldSlots + c * capacity, oldCount, fadeBus, len);
  for(size_t j = 0; j < filters; ++j){
    float* b = bus[j];
    const float* o = fadeBus[j];
    for(size_t i = 0; i < len; ++i)
      b[i] = gin[i] * b[i] + gout[i] * o[i];
  }
  filter(c, bus, out, len);
}

void DarkVelvet::filter(size_t c, float (*bus)[CHUNK], float* out, size_t len){
  memset(out, 0, len * sizeof(float));
  for(size_t j = 0; j < filters; ++j){
    const float a = coeff[j];
    float s0 = state[c][j][0], s1 = state[c][j][1];
    const float* b = bus[j];
    for(size_t i = 0; i < len; ++i){
      s0 += a * (b[i] - s0);
      s1 += a * (s0 - s1);
      out[i] += s1;
    }
    state[c][j][0] = s0;
    state[c][j][1] = s1;
  }
}

void DarkVelvet::setDictionary(size_t k, float brightHz, float darkHz){
  filters = std::min(std::max(k, (size_t)2), MAX_FILTERS);
  bright = std::max(brightHz, 1.0f);
  dark = std::max(darkHz, 1.0f);
  design();
  clearFilters();
  fading = false;
  pending = false;
  if(running){
    // one compare per pulse: the playing table's filters stay in range
    for(size_t i = 0; i < outputs * capacity; ++i)
      slots[i] = std::min(slots[i], (uint8_t)(filters - 1));
    startDraw();
    cut = true;
  }else{
    drawing = false;
    generate();
  }
}

DarkVelvet* DarkVelvet::create(float sr, float maxLength, float maxDensity, size_t outputs){
  outputs = clampOutputs(outputs);
  DarkVelvet* obj = new DarkVelvet(sr, maxLength, maxDensity, outputs,
                                   allocate(sr, maxLength, maxDensity, outputs), new float[MAX_FILTERS][CHUNK]);
  obj->setDensity(maxDensity);
  return obj;
}

void DarkVelvet::destroy(DarkVelvet* obj){
  if(obj){
    delete[] obj->fadeBus;
    release(obj);
    delete obj;
  }
}
