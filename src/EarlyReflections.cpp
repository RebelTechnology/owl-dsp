#include "EarlyReflections.h"

void EarlyReflections::init(){
  line = DelayLine<NO_INTERPOLATION>::create(maxOffset + CHUNK + 1);
  times = new float[outputs * capacity];
  amps = new float[outputs * capacity];
  groupOf = new uint8_t[outputs * capacity];
  memset(groupOf, 0, outputs * capacity);
  groupSum = new float[MAX_GROUPS * CHUNK];
  for(size_t t = 0; t < 2; ++t){
    tables[t].offsets = new uint32_t[outputs * capacity];
    tables[t].gains = new float[outputs * capacity];
    tables[t].groups = new uint8_t[outputs * capacity];
    memset(tables[t].count, 0, sizeof(tables[t].count));
    memset(tables[t].state, 0, sizeof(tables[t].state));
    memset(tables[t].active, 0, sizeof(tables[t].active));
    for(size_t k = 0; k < MAX_GROUPS; ++k){
      tables[t].b0[k] = 1;
      tables[t].b1[k] = tables[t].a1[k] = 0;
      tables[t].filtered[k] = false;
    }
  }
  for(size_t k = 0; k < MAX_GROUPS; ++k){
    groupLow[k] = groupHigh[k] = 1;
    groupFrequency[k] = 1000;
  }
  memset(patternCount, 0, sizeof(patternCount));
  current = &tables[0];
  next = &tables[1];
}

EarlyReflections::~EarlyReflections(){
  DelayLine<NO_INTERPOLATION>::destroy(line);
  delete[] times;
  delete[] amps;
  delete[] groupOf;
  delete[] groupSum;
  for(size_t t = 0; t < 2; ++t){
    delete[] tables[t].offsets;
    delete[] tables[t].gains;
    delete[] tables[t].groups;
  }
}

bool EarlyReflections::insert(size_t c, float t, float g, size_t group){
  float* tc = times + c * capacity;
  float* ac = amps + c * capacity;
  uint8_t* gc = groupOf + c * capacity;
  size_t n = patternCount[c];
  if(n == capacity){
    if(t >= tc[n - 1])
      return false;
    --n;
  }
  size_t i = n;
  while(i > 0 && tc[i - 1] > t){
    tc[i] = tc[i - 1];
    ac[i] = ac[i - 1];
    gc[i] = gc[i - 1];
    --i;
  }
  tc[i] = t;
  ac[i] = g;
  gc[i] = (uint8_t)std::min(group, MAX_GROUPS - 1);
  patternCount[c] = n + 1;
  return true;
}

void EarlyReflections::derive(Table* t){
  deriveFilters(t);
  for(size_t c = 0; c < outputs; ++c)
    deriveOutput(t, c);
}

void EarlyReflections::deriveFilters(Table* t){
  for(size_t k = 0; k < MAX_GROUPS; ++k){
    const float low = groupLow[k], high = groupHigh[k];
    t->filtered[k] = !(low == 1 && high == 1);
    const float K = tanf((float)M_PI * groupFrequency[k] / sr);
    const float norm = 1.0f / (K + 1);
    t->b0[k] = (low * K + high) * norm;
    t->b1[k] = (low * K - high) * norm;
    t->a1[k] = (K - 1) * norm;
  }
}

void EarlyReflections::deriveOutput(Table* t, size_t c){
  const float* tc = times + c * capacity;
  const float* ac = amps + c * capacity;
  const uint8_t* gc = groupOf + c * capacity;
  uint32_t* k = t->offsets + c * capacity;
  float* g = t->gains + c * capacity;
  uint8_t* q = t->groups + c * capacity;
  size_t n = 0;
  uint32_t active = 0;
  const float scale = size * sr;
  for(size_t m = 0; m < patternCount[c]; ++m){
    // the offset in range before it becomes an index, NaN too (fabs_below(): under -ffast-math a float compare can
    // let NaN through, and the max can return it or 0)
    float pos = std::max(tc[m] * scale + 0.5f, 0.0f);
    if(!fabs_below(pos, (float)maxOffset + 1.0f))
      break;
    uint32_t off = (uint32_t)pos;
    // a tap of the same group on this sample, among those already there
    size_t j = n;
    while(j > 0 && k[j - 1] == off && q[j - 1] != gc[m])
      --j;
    if(j > 0 && k[j - 1] == off){
      g[j - 1] += ac[m];
    }else{
      k[n] = off;
      g[n] = ac[m];
      q[n] = gc[m];
      if(t->filtered[gc[m]])
        active |= 1u << gc[m];
      ++n;
    }
  }
  t->count[c] = n;
  t->active[c] = active;
}

void EarlyReflections::carryState(){
  for(size_t c = 0; c < outputs; ++c)
    for(size_t k = 0; k < MAX_GROUPS; ++k)
      next->state[c][k] = (next->active[c] & (1u << k)) ? current->state[c][k] : 0.0f;
}

void EarlyReflections::scatterPart(size_t limit){
  const size_t c = scatterNext;
  const size_t count = scatterCount;
  const float length = scatterLength;
  const float cell = scatterCell;
  const float rate = scatterRate;
  const Shape shape = scatterShape;
  float* tc = times + c * capacity;
  float* ac = amps + c * capacity;
  if(scatterTap == 0){
    scatterRng.setSeed(scatterSeed + (uint32_t)c * 0x9e3779b9u);
    scatterEnergy = 0;
    memset(groupOf + c * capacity, 0, count);
  }
  const size_t end = count - scatterTap > limit ? scatterTap + limit : count;
  RandomSource rng = scatterRng;
  float energy = scatterEnergy;
  for(size_t m = scatterTap; m < end; ++m){
    float t = ((float)m + rng.nextFloat()) * cell;
    uint32_t bits = rng.next();
    float v = expf(rate * (shape == REVERSE ? length - t : t));
    tc[m] = t;
    ac[m] = (bits & 0x80000000u) ? v : -v;
    energy += v * v;
  }
  scatterRng = rng;
  scatterEnergy = energy;
  scatterTap = end;
  if(end < count)
    return;
  if(energy > 0){
    float scale = 1.0f / sqrtf(energy);
    for(size_t m = 0; m < count; ++m)
      ac[m] *= scale;
  }
  patternCount[c] = count;
  scatterTap = 0;
  ++scatterNext;
}

void EarlyReflections::step(){
  if(scatterNext < outputs){
    scatterPart(STAGE_TAPS);
    return;
  }
  if(!deriveWanted || fading)
    return;
  if(deriveNext == 0)
    deriveFilters(next);
  deriveOutput(next, deriveNext++);
  if(deriveNext < outputs)
    return;
  deriveWanted = false;
  carryState();
  if(fadeLength == 0){
    swapTables();
  }else{
    fading = true;
    fadeTotal = fadeLength;
    fadePosition = 0;
  }
}

void EarlyReflections::update(){
  if(staged && running){
    // step() derives the table over the next process() calls
    deriveWanted = true;
    deriveNext = 0;
    return;
  }
  if(fading){
    pending = true;
    return;
  }
  derive(next);
  carryState();
  if(!running || fadeLength == 0){
    swapTables();
  }else{
    fading = true;
    fadeTotal = fadeLength;
    fadePosition = 0;
  }
}

void EarlyReflections::endFade(){
  swapTables();
  fading = false;
  if(pending){
    pending = false;
    update();
  }
}

void EarlyReflections::accumulate(const float* data, size_t mask, size_t first, float g, float* out, size_t len){
  size_t start = first & mask;
  size_t n = std::min(len, mask + 1 - start);
  const float* p = data + start;
  for(size_t i = 0; i < n; ++i)
    out[i] += g * p[i];
  p = data;
  for(size_t i = n; i < len; ++i)
    out[i] += g * p[i - n];
}

void EarlyReflections::accumulate4(const float* const* p, const float* g, float* out, size_t len){
  const float* p0 = p[0];
  const float* p1 = p[1];
  const float* p2 = p[2];
  const float* p3 = p[3];
  const float g0 = g[0], g1 = g[1], g2 = g[2], g3 = g[3];
  size_t i = 0;
  for(; i + 4 <= len; i += 4){
    float o0 = out[i], o1 = out[i + 1], o2 = out[i + 2], o3 = out[i + 3];
    o0 += g0 * p0[i]; o1 += g0 * p0[i + 1]; o2 += g0 * p0[i + 2]; o3 += g0 * p0[i + 3];
    o0 += g1 * p1[i]; o1 += g1 * p1[i + 1]; o2 += g1 * p1[i + 2]; o3 += g1 * p1[i + 3];
    o0 += g2 * p2[i]; o1 += g2 * p2[i + 1]; o2 += g2 * p2[i + 2]; o3 += g2 * p2[i + 3];
    o0 += g3 * p3[i]; o1 += g3 * p3[i + 1]; o2 += g3 * p3[i + 2]; o3 += g3 * p3[i + 3];
    out[i] = o0; out[i + 1] = o1; out[i + 2] = o2; out[i + 3] = o3;
  }
  for(; i < len; ++i)
    out[i] += g0 * p0[i] + g1 * p1[i] + g2 * p2[i] + g3 * p3[i];
}

void EarlyReflections::renderBlocked(const float* data, size_t mask, size_t base, const uint32_t* k, const float* g,
                                     size_t count, float* out, size_t len){
  size_t m = 0;
  while(m < count){
    const float* p[4];
    size_t j = 0;
    for(; j < 4 && m + j < count; ++j){
      const size_t start = (base - k[m + j]) & mask;
      if(start + len > mask + 1)
        break;
      p[j] = data + start;
    }
    if(j == 4){
      accumulate4(p, g + m, out, len);
      m += 4;
    }else{
      accumulate(data, mask, base - k[m], g[m], out, len);
      ++m;
    }
  }
}

void EarlyReflections::render(Table* t, size_t c, float* out, size_t len){
  const float* data = line->getData();
  const size_t mask = line->getSize() - 1;
  const size_t base = line->getWriteIndex() - len;
  const uint32_t* k = t->offsets + c * capacity;
  const float* g = t->gains + c * capacity;
  memset(out, 0, len * sizeof(float));
  const uint32_t active = t->active[c];
  if(active == 0){
    if(blocked){
      renderBlocked(data, mask, base, k, g, t->count[c], out, len);
      return;
    }
    for(size_t m = 0; m < t->count[c]; ++m)
      accumulate(data, mask, base - k[m], g[m], out, len);
    return;
  }
  // unfiltered groups straight into out, filtered ones into their sums
  const uint8_t* q = t->groups + c * capacity;
  float* sums[MAX_GROUPS];
  for(size_t j = 0; j < MAX_GROUPS; ++j){
    sums[j] = (active & (1u << j)) ? groupSum + j * CHUNK : out;
    if(sums[j] != out)
      memset(sums[j], 0, len * sizeof(float));
  }
  for(size_t m = 0; m < t->count[c]; ++m)
    accumulate(data, mask, base - k[m], g[m], sums[q[m]], len);
  for(size_t j = 0; j < MAX_GROUPS; ++j){
    if(!(active & (1u << j)))
      continue;
    const float b0 = t->b0[j], b1 = t->b1[j], a1 = t->a1[j];
    const float* x = sums[j];
    float s = t->state[c][j];
    for(size_t i = 0; i < len; ++i){
      float y = b0 * x[i] + s;
      s = b1 * x[i] - a1 * y;
      out[i] += y;
    }
    t->state[c][j] = s;
  }
}

float EarlyReflections::wallGain(const float* beta, const int* hits){
  float base[6];
  int power[6];
  int m = 0;
  for(int w = 0; w < 6; ++w){
    if(hits[w] == 0)
      continue;
    int p = 0;
    while(p < m && base[p] != beta[w])
      ++p;
    if(p == m){
      base[m] = beta[w];
      power[m++] = 0;
    }
    power[p] += hits[w];
  }
  float g = 1.0f;
  for(int p = 0; p < m; ++p)
    g *= powf(base[p], (float)power[p]);
  return g;
}

void EarlyReflections::wallHits(int i, int* low, int* high){
  const int far = (std::abs(i) + 1) / 2, near = std::abs(i) / 2;
  *high = i > 0 ? far : near;
  *low = i > 0 ? near : far;
}

void EarlyReflections::setTaps(size_t c, const float* t, const float* g, size_t n, const uint8_t* groups){
  if(c >= outputs)
    return;
  finishScatter();
  patternCount[c] = 0;
  for(size_t m = 0; m < n; ++m)
    insert(c, std::max(t[m], 0.0f), g[m], groups ? groups[m] : 0);
  update();
}

void EarlyReflections::setTaps(const float* t, const float* g, size_t n, const uint8_t* groups){
  scatterNext = outputs;
  scatterTap = 0;
  for(size_t c = 0; c < outputs; ++c){
    patternCount[c] = 0;
    for(size_t m = 0; m < n; ++m)
      insert(c, std::max(t[m], 0.0f), g[m], groups ? groups[m] : 0);
  }
  update();
}

void EarlyReflections::setGroupFilter(size_t group, float low, float high, float frequency){
  if(group >= MAX_GROUPS)
    return;
  frequency = clampf(frequency, 1.0f, 0.49f * sr);
  if(low == groupLow[group] && high == groupHigh[group] && frequency == groupFrequency[group])
    return;
  groupLow[group] = low;
  groupHigh[group] = high;
  groupFrequency[group] = frequency;
  update();
}

void EarlyReflections::scatter(size_t count, float length, Shape shape, float t60, uint32_t seed){
  count = std::min(count, capacity);
  length = std::max(length, 0.0f);
  scatterCount = count;
  scatterLength = length;
  scatterCell = count ? length / count : 0;
  scatterRate = shape != GATE && t60 > 0 && is_finite(t60) ? -6.907755279f / t60 : 0.0f; // ln(10^-3)
  scatterShape = shape;
  scatterSeed = seed;
  scatterNext = 0;
  scatterTap = 0;
  if(!(staged && running))
    finishScatter();
  update();
}

size_t EarlyReflections::setRoom(const Room& room){
  float l[3], s[3], r[3];
  for(int a = 0; a < 3; ++a){
    l[a] = std::max(room.size[a], 0.01f);
    s[a] = clampf(room.source[a], 0.0f, l[a]);
    r[a] = clampf(room.listener[a], 0.0f, l[a]);
  }
  float beta[6];
  for(int w = 0; w < 6; ++w)
    beta[w] = clampf(room.walls[w] < 0 ? room.reflection : room.walls[w], 0.0f, 1.0f);
  int hits[6];
  const float c0 = std::max(room.c, 1.0f);
  const float d0 = std::max(sqrtf((s[0] - r[0]) * (s[0] - r[0]) + (s[1] - r[1]) * (s[1] - r[1]) +
                             (s[2] - r[2]) * (s[2] - r[2])), 0.01f);
  const float reach = maxLength * c0;
  const int order = std::max(room.order, 0);
  const int groups = std::clamp(room.groups, 1, (int)MAX_GROUPS);
  scatterNext = outputs;
  scatterTap = 0;
  for(size_t c = 0; c < outputs; ++c){
    patternCount[c] = 0;
    float rx = outputs > 1 ? r[0] + ((float)c - 0.5f * (outputs - 1)) * room.spacing : r[0];
    for(int i = -order; i <= order; ++i){
      float dx = image(i, l[0], s[0]) - rx;
      int oi = std::abs(i);
      wallHits(i, &hits[0], &hits[1]);
      for(int j = oi - order; j <= order - oi; ++j){
        float dy = image(j, l[1], s[1]) - r[1];
        int oj = oi + std::abs(j);
        wallHits(j, &hits[2], &hits[3]);
        for(int k = oj - order; k <= order - oj; ++k){
          int n = oj + std::abs(k);
          if(n == 0 && !room.direct)
            continue;
          float dz = image(k, l[2], s[2]) - r[2];
          float d = sqrtf(dx * dx + dy * dy + dz * dz);
          if(d > reach)
            continue;
          wallHits(k, &hits[4], &hits[5]);
          const float w = wallGain(beta, hits);
          if(w == 0)
            continue;
          float g = w * d0 / std::max(d, 0.01f);
          insert(c, d / c0, g, (size_t)(std::min(std::max(n, 1), groups) - 1));
        }
      }
    }
  }
  update();
  return patternCount[0];
}

void EarlyReflections::setSize(float scale){
  scale = clampf(scale, 0.01f, 16.0f);
  if(scale != size){
    size = scale;
    update();
  }
}

void EarlyReflections::setStagedUpdate(bool on){
  if(on == staged)
    return;
  staged = on;
  if(!on){
    finishScatter();
    if(deriveWanted){
      deriveWanted = false;
      update();
    }
  }
}

void EarlyReflections::clear(){
  line->clear();
  memset(tables[0].state, 0, sizeof(tables[0].state));
  memset(tables[1].state, 0, sizeof(tables[1].state));
  if(fading){
    fading = false;
    swapTables();
    if(pending){
      pending = false;
      derive(next);
      swapTables();
    }
  }
  finishScatter();
  if(deriveWanted){
    deriveWanted = false;
    derive(next);
    swapTables();
  }
  running = false;
}

void EarlyReflections::process(const float* in, float* const* outs, size_t len, size_t n){
  n = std::min(n, outputs);
  running = true;
  if(staged)
    step();
  float buf[MAX_OUTPUTS][CHUNK];
  float other[CHUNK];
  float fade[CHUNK];
  for(size_t done = 0; done < len;){
    size_t m = std::min(CHUNK, len - done);
    if(fading)
      m = std::min(m, fadeTotal - fadePosition);
    line->write(in + done, m);
    if(fading){
      const float inc = 1.0f / fadeTotal;
      for(size_t i = 0; i < m; ++i){
        float s = quarterSine((fadePosition + i + 1) * inc);
        fade[i] = s * s;
      }
    }
    for(size_t c = 0; c < n; ++c){
      render(current, c, buf[c], m);
      if(fading){
        render(next, c, other, m);
        float* a = buf[c];
        for(size_t i = 0; i < m; ++i)
          a[i] += fade[i] * (other[i] - a[i]);
      }
    }
    for(size_t c = 0; c < n; ++c)
      memcpy(outs[c] + done, buf[c], m * sizeof(float));
    done += m;
    if(fading){
      fadePosition += m;
      if(fadePosition >= fadeTotal)
        endFade();
    }
  }
}

EarlyReflections* EarlyReflections::create(float sr, float maxLength, size_t maxTaps, size_t outputs){
  size_t n = outputs < 1 ? 1 : outputs > MAX_OUTPUTS ? MAX_OUTPUTS : outputs;
  EarlyReflections* obj = new EarlyReflections(sr, std::max(maxLength, 0.0f), maxTaps, n);
  obj->init();
  return obj;
}
