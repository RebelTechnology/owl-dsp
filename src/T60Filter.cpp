#include <float.h>
#include "T60Filter.h"
#include "DspHelpers.h"

void T60Filter::startRamp(float* cur, const float* tgt, float* inc, size_t n, bool snap){
  if(snap || ramp == 0){
    memcpy(cur, tgt, n * sizeof(float));
    remaining = 0;
  }else{
    float scale = 1.0f / ramp;
    for(size_t i = 0; i < n; ++i)
      inc[i] = (tgt[i] - cur[i]) * scale;
    remaining = ramp;
  }
}

void T60Filter::firstOrder(const float* input, float* output, size_t len, float* c,
                           const float* inc, float& state){
  float b0 = c[0], b1 = c[1], a1 = c[2];
  float s = state;
  if(inc){
    const float db0 = inc[0], db1 = inc[1], da1 = inc[2];
    for(size_t n = 0; n < len; ++n){
      b0 += db0;
      b1 += db1;
      a1 += da1;
      float x = input[n];
      float y = b0 * x + s;
      s = b1 * x + a1 * y;
      output[n] = y;
    }
    c[0] = b0;
    c[1] = b1;
    c[2] = a1;
  }else{
    for(size_t n = 0; n < len; ++n){
      float x = input[n];
      float y = b0 * x + s;
      s = b1 * x + a1 * y;
      output[n] = y;
    }
  }
  state = s;
}

void T60Filter::processFirstOrder(float* input, float* output, size_t len, float* cur,
                                  const float* tgt, const float* inc, float& state){
  size_t n = 0;
  if(remaining > 0){
    n = std::min(len, remaining);
    firstOrder(input, output, n, cur, inc, state);
    remaining -= n;
    if(remaining == 0)
      memcpy(cur, tgt, 3 * sizeof(float));
  }
  if(n < len)
    firstOrder(input + n, output + n, len - n, cur, NULL, state);
}

void OnePoleT60Filter::design(bool snap){
  float g0 = exp10f(gainDb(t60Low, delay, sr) / 20.0f);
  float gn = exp10f(gainDb(t60High, delay, sr) / 20.0f);
  // |p| < 1 for any positive g0, gn
  float p = (g0 - gn) / (g0 + gn);
  tgt[0] = g0 * (1.0f - p);
  tgt[1] = 0.0f;
  tgt[2] = p;
  startRamp(cur, tgt, inc, 3, snap);
}

OnePoleT60Filter::OnePoleT60Filter(float sr, float delay, float t60Low, float t60High)
  : T60Filter(sr, delay), t60Low(t60Low), t60High(t60High) {
  design(true);
}

void OnePoleT60Filter::setT60(float low, float high){
  t60Low = low;
  t60High = high;
  design(false);
}

void OnePoleT60Filter::process(float* input, float* output, size_t len){
  processFirstOrder(input, output, len, cur, tgt, inc, state);
}

OnePoleT60Filter* OnePoleT60Filter::create(float sr, float delay, float t60Low, float t60High){
  return new OnePoleT60Filter(sr, delay, t60Low, t60High);
}

void OnePoleT60Filter::destroy(OnePoleT60Filter* obj){
  delete obj;
}

void ShelfT60Filter::design(bool snap){
  designShelf(tgt, exp10f(gainDb(t60Low, delay, sr) / 20.0f),
              exp10f(gainDb(t60High, delay, sr) / 20.0f), crossover, sr);
  startRamp(cur, tgt, inc, 3, snap);
}

void ShelfT60Filter::designShelf(float* c, float gl, float gh, float crossover, float sr){
  firstOrderLowShelf(c, gl, gh, tanf(float(M_PI) * crossover / sr));
}

ShelfT60Filter::ShelfT60Filter(float sr, float delay, float t60Low, float t60High, float crossover)
  : T60Filter(sr, delay), t60Low(t60Low), t60High(t60High), crossover(clampCrossover(crossover, sr)) {
  design(true);
}

void ShelfT60Filter::setT60(float low, float high){
  t60Low = low;
  t60High = high;
  design(false);
}

void ShelfT60Filter::process(float* input, float* output, size_t len){
  processFirstOrder(input, output, len, cur, tgt, inc, state);
}

ShelfT60Filter* ShelfT60Filter::create(float sr, float delay, float t60Low, float t60High,
                                       float crossover){
  return new ShelfT60Filter(sr, delay, t60Low, t60High, crossover);
}

void ShelfT60Filter::destroy(ShelfT60Filter* obj){
  delete obj;
}

void ThreeBandT60Filter::shelf(float* c, float gl, float gh, float t){
  firstOrderLowShelf(c, gl, gh, t);
}

float ThreeBandT60Filter::midDb(float* c, float gl, float gh, float x) const {
  float gm = exp10f(x / 20.0f);
  shelf(c, gl, gm, tLow);
  shelf(c + 3, 1.0f, gh / gm, tHigh);
  return 20.0f * log10f(firstOrderMagnitude(c, pMid) * firstOrderMagnitude(c + 3, pMid));
}

void ThreeBandT60Filter::design(bool snap){
  const float dl = gainDb(t60Low, delay, sr);
  const float dm = gainDb(t60Mid, delay, sr);
  const float dh = gainDb(t60High, delay, sr);
  const float gl = exp10f(dl / 20.0f), gh = exp10f(dh / 20.0f);
  const float lo = std::min(dl, std::min(dm, dh)), hi = std::max(dl, std::max(dm, dh));
  float c[6];
  float x0 = dm, h0 = midDb(c, gl, gh, x0);
  float bestX = x0, bestErr = fabsf(h0 - dm);
  // close enough: 0.001% of the mid T60
  const float tolerance = 1e-5f * fabsf(dm);
  float x1 = std::min(std::max(x0 + dm - h0, lo), hi);
  for(size_t pass = 0; pass < MID_PASSES && bestErr > tolerance && x1 != x0; ++pass){
    float h1 = midDb(c, gl, gh, x1);
    if(fabsf(h1 - dm) < bestErr){
      bestErr = fabsf(h1 - dm);
      bestX = x1;
    }
    if(h1 == h0)
      break;
    float x2 = x1 + (dm - h1) * (x1 - x0) / (h1 - h0);
    x0 = x1;
    h0 = h1;
    x1 = std::min(std::max(x2, lo), hi);
  }
  midDb(tgt, gl, gh, bestX);
  startRamp(cur, tgt, inc, 6, snap || !started);
}

void ThreeBandT60Filter::updateCrossovers(){
  pMid = phi(2.0f * float(M_PI) * getMidFrequency() / sr);
  tLow = tanf(float(M_PI) * lowCrossover / sr);
  tHigh = tanf(float(M_PI) * highCrossover / sr);
}

void ThreeBandT60Filter::shelves(const float* input, float* output, size_t len, const float* dc){
  float b0 = cur[0], b1 = cur[1], a1 = cur[2];
  float c0 = cur[3], c1 = cur[4], c2 = cur[5];
  float s1 = state[0], s2 = state[1];
  if(dc){
    for(size_t n = 0; n < len; ++n){
      b0 += dc[0];
      b1 += dc[1];
      a1 += dc[2];
      c0 += dc[3];
      c1 += dc[4];
      c2 += dc[5];
      float x = input[n];
      float y1 = b0 * x + s1;
      s1 = b1 * x + a1 * y1;
      float y = c0 * y1 + s2;
      s2 = c1 * y1 + c2 * y;
      output[n] = y;
    }
    cur[0] = b0;
    cur[1] = b1;
    cur[2] = a1;
    cur[3] = c0;
    cur[4] = c1;
    cur[5] = c2;
  }else{
    for(size_t n = 0; n < len; ++n){
      float x = input[n];
      float y1 = b0 * x + s1;
      s1 = b1 * x + a1 * y1;
      float y = c0 * y1 + s2;
      s2 = c1 * y1 + c2 * y;
      output[n] = y;
    }
  }
  state[0] = s1;
  state[1] = s2;
}

ThreeBandT60Filter::ThreeBandT60Filter(float sr, float delay, float t60Low, float t60Mid, float t60High,
                                       float lowCrossover, float highCrossover)
  : T60Filter(sr, delay), t60Low(t60Low), t60Mid(t60Mid), t60High(t60High),
    lowCrossover(clampCrossover(std::min(lowCrossover, highCrossover), sr)),
    highCrossover(clampCrossover(std::max(lowCrossover, highCrossover), sr)) {
  updateCrossovers();
  design(true);
}

float ThreeBandT60Filter::interpolateT60(const float* bands, float hz){
  float k = log2f(hz / getBandFrequency(0));
  if(!(k > 0.0f))
    return bands[0];
  // k becomes an index: NaN to the top band too (fabs_below(), as under -ffast-math a float compare can let NaN
  // through)
  if(!fabs_below(k, (float)(BANDS - 1)))
    return bands[BANDS - 1];
  size_t i = (size_t)k;
  float f = k - (float)i;
  // dB per pass of one sample at a rate high enough that MIN_GAIN_DB
  // clips only T60s under a microsecond; 0 for a frozen band
  const float rate = 1e6f;
  float db = (1.0f - f) * gainDb(bands[i], 1.0f, rate) + f * gainDb(bands[i + 1], 1.0f, rate);
  return db < 0.0f ? t60(db, 1.0f, rate) : INFINITY;
}

void ThreeBandT60Filter::setT60(float low, float mid, float high){
  t60Low = low;
  t60Mid = mid;
  t60High = high;
  design(false);
}

void ThreeBandT60Filter::setT60(const float* bands){
  setT60(bands[0], interpolateT60(bands, getMidFrequency()), bands[BANDS - 1]);
}

void ThreeBandT60Filter::setCrossovers(float low, float high){
  lowCrossover = clampCrossover(std::min(low, high), sr);
  highCrossover = clampCrossover(std::max(low, high), sr);
  updateCrossovers();
  design(false);
}

void ThreeBandT60Filter::process(float* input, float* output, size_t len){
  started = true;
  size_t n = 0;
  if(remaining > 0){
    n = std::min(len, remaining);
    shelves(input, output, n, inc);
    remaining -= n;
    if(remaining == 0)
      memcpy(cur, tgt, sizeof(tgt));
  }
  if(n < len)
    shelves(input + n, output + n, len - n, NULL);
}

ThreeBandT60Filter* ThreeBandT60Filter::create(float sr, float delay, float t60Low, float t60Mid, float t60High,
                                               float lowCrossover, float highCrossover){
  ASSERT(std::max(lowCrossover, highCrossover) < 0.5f * sr, "crossover above Nyquist");
  return new ThreeBandT60Filter(sr, delay, t60Low, t60Mid, t60High, lowCrossover, highCrossover);
}

ThreeBandT60Filter* ThreeBandT60Filter::create(float sr, float delay, float t60Low, float t60High){
  return create(sr, delay, t60Low, sqrtf(t60Low * t60High), t60High);
}

ThreeBandT60Filter* ThreeBandT60Filter::create(float sr, float delay, const float* bands,
                                               float lowCrossover, float highCrossover){
  ThreeBandT60Filter* f = create(sr, delay, bands[0], bands[BANDS - 1], bands[BANDS - 1],
                                 lowCrossover, highCrossover);
  f->setT60(bands);
  return f;
}

void ThreeBandT60Filter::destroy(ThreeBandT60Filter* obj){
  delete obj;
}

float TwoStageT60Filter::peakDb(float o2, float v2, bool cut){
  float x = (1.0f - o2) * (1.0f - o2);
  float y = o2 * (1.0f / (Q * Q));
  float db = 10.0f * log10f((x + v2 * y) / (x + y));
  return cut ? -db : db;
}

float TwoStageT60Filter::v2(float db){
  return exp10f(fabsf(db) / 10.0f);
}

float TwoStageT60Filter::warped(float hz, size_t band) const {
  float r = tanf(float(M_PI) * hz / sr) / tanf(float(M_PI) * getBandFrequency(band) / sr);
  return r * r;
}

void TwoStageT60Filter::sectionParams(float* p, float db){
  float v = exp10f(fabsf(db) / 20.0f);
  if(db >= 0){
    p[0] = 1.0f / Q;
    p[1] = (v - 1.0f) / Q;
  }else{
    p[0] = v / Q;
    p[1] = (1.0f - v) / Q;
  }
}

void TwoStageT60Filter::sectionCoefficients(size_t band, const float* p, float* c) const {
  float g = bandG[band];
  float a1 = 1.0f / (1.0f + g * (g + p[0]));
  c[0] = a1;
  c[1] = g * a1;
  c[2] = p[1];
}

void TwoStageT60Filter::solve(float* a, float* b, size_t n, size_t m){
  for(size_t k = 0; k < n; ++k){
    size_t p = k;
    for(size_t i = k + 1; i < n; ++i)
      if(fabsf(a[i * n + k]) > fabsf(a[p * n + k]))
        p = i;
    if(p != k){
      for(size_t j = 0; j < n; ++j){
        float t = a[k * n + j]; a[k * n + j] = a[p * n + j]; a[p * n + j] = t;
      }
      for(size_t j = 0; j < m; ++j){
        float t = b[k * m + j]; b[k * m + j] = b[p * m + j]; b[p * m + j] = t;
      }
    }
    float d = 1.0f / a[k * n + k];
    for(size_t i = k + 1; i < n; ++i){
      float f = a[i * n + k] * d;
      for(size_t j = k; j < n; ++j)
        a[i * n + j] -= f * a[k * n + j];
      for(size_t j = 0; j < m; ++j)
        b[i * m + j] -= f * b[k * m + j];
    }
  }
  for(size_t k = n; k-- > 0;){
    float d = 1.0f / a[k * n + k];
    for(size_t j = 0; j < m; ++j){
      float s = b[k * m + j];
      for(size_t i = k + 1; i < n; ++i)
        s -= a[k * n + i] * b[i * m + j];
      b[k * m + j] = s * d;
    }
  }
}

void TwoStageT60Filter::init(){
  const float pv = v2(PROTOTYPE_DB);
  memset(eqState, 0, sizeof(eqState));
  for(size_t i = 0; i < BANDS; ++i){
    bandG[i] = tanf(float(M_PI) * getBandFrequency(i) / sr);
    bandG2[i] = 2.0f * bandG[i];
    bandInv[i] = 1.0f / (bandG[i] * bandG[i]);
    phis[i] = phi(2.0f * float(M_PI) * getBandFrequency(i) / sr);
    for(size_t k = 0; k < BANDS; ++k){
      omega2[i * BANDS + k] = warped(getBandFrequency(i), k);
      protoDb[i * BANDS + k] = peakDb(omega2[i * BANDS + k], pv, false) / PROTOTYPE_DB;
      protoInv[i * BANDS + k] = i == k ? 1.0f : 0.0f;
    }
  }
  float a[BANDS * BANDS];
  memcpy(a, protoDb, sizeof(a));
  solve(a, protoInv, BANDS, BANDS);
  const float octaves = log2f(bandG[BANDS - 1] / bandG[0]) + 2 * GRID_OCTAVES;
  uniformPoints = std::min((size_t)ceilf(octaves * GRID_STEPS) + 1, UNIFORM_MAX);
  uniformStep = octaves / (uniformPoints - 1);
}

void TwoStageT60Filter::fitStart(Design& d, Design::Phase then){
  const float* r = d.residual;
  for(size_t i = 0; i < BANDS; ++i){
    float s = 0;
    for(size_t k = 0; k < BANDS; ++k)
      s += protoInv[i * BANDS + k] * r[k];
    d.fitG[i] = s;
  }
  d.fitErr = INFINITY;
  d.fitPass = 0;
  d.fitColumn = 0;
  d.fitThen = then;
  d.phase = Design::FIT_COLUMN;
}

void TwoStageT60Filter::interactionColumn(const float* g, float* x, size_t k) const {
  if(fabsf(g[k]) < 1e-3f){
    for(size_t i = 0; i < BANDS; ++i)
      x[i * BANDS + k] = protoDb[i * BANDS + k];
  }else{
    const float v = v2(g[k]);
    const float scale = 1.0f / g[k];
    for(size_t i = 0; i < BANDS; ++i)
      x[i * BANDS + k] = peakDb(omega2[i * BANDS + k], v, g[k] < 0) * scale;
  }
}

void TwoStageT60Filter::fitColumnStep(Design& d){
  interactionColumn(d.fitG, d.fitX, d.fitColumn);
  if(++d.fitColumn == BANDS)
    d.phase = Design::FIT_SOLVE;
}

void TwoStageT60Filter::fitSolveStep(Design& d){
  const float* r = d.residual;
  float* g = d.fitG;
  float* x = d.fitX;
  float next[BANDS];
  float err = 0;
  for(size_t i = 0; i < BANDS; ++i){
    float s = 0;
    for(size_t k = 0; k < BANDS; ++k)
      s += x[i * BANDS + k] * g[k];
    err = std::max(err, fabsf(s - r[i]));
    next[i] = r[i];
  }
  // A pass gone to NaN or inf is never kept: is_finite(), as -ffinite-math-only leaves a NaN's comparisons to the
  // code generated
  if(is_finite(err) && (d.fitPass == 0 || err < d.fitErr)){
    d.fitErr = err;
    memcpy(d.gains, g, sizeof(d.gains));
  }
  if(d.fitPass + 1 < PASSES){
    solve(x, next, BANDS, 1);
    memcpy(g, next, sizeof(next));
  }
  d.fitColumn = 0;
  d.phase = ++d.fitPass == PASSES ? d.fitThen : Design::FIT_COLUMN;
}

float TwoStageT60Filter::responseDb(Design& d, float t2, const float* v) const {
  const float p = t2 / (1.0f + t2);
  const float* c = d.shelf;
  float b = c[0] + c[1], a = 1.0f - c[2];
  float m = (b * b - 4.0f * c[0] * c[1] * p) / (a * a + 4.0f * c[2] * p);
  float db = 0;
  for(size_t k = 0; k < BANDS; ++k){
    const float o2 = t2 * bandInv[k];
    const float x = (1.0f - o2) * (1.0f - o2);
    const float y = o2 * (1.0f / (Q * Q));
    m *= d.gains[k] < 0 ? (x + y) / (x + v[k] * y) : (x + v[k] * y) / (x + y);
    if(m > 1e15f || m < 1e-15f){
      db += 10.0f * log10f(m);
      m = 1;
      ++d.logs;
    }
  }
  return db + 10.0f * log10f(m);
}

float TwoStageT60Filter::warpedT2(float u) const {
  return bandG[0] * bandG[0] * exp2f(2.0f * u);
}

void TwoStageT60Filter::searchStart(Design& d, Design::Phase then){
  d.searchThen = then;
  memset(d.over, 0, sizeof(d.over));
  float total = 0;
  for(size_t k = 0; k < BANDS; ++k){
    // past float's range, or NaN: no usable design (fabs_below(), as under -ffast-math a float compare can let NaN
    // through)
    if(!fabs_below(d.gains[k], nextafterf(MAX_SECTION_DB, FLT_MAX))){
      d.searchTop = HUGE_DB;
      d.phase = then;
      return;
    }
    d.searchV[k] = v2(d.gains[k]);
    total += fabsf(d.gains[k]);
  }
  d.searchTotal = total;
  d.searchStep = exp2f(2.0f * uniformStep);
  d.searchT2 = warpedT2(-(float)GRID_OCTAVES);
  d.searchN = 0;
  d.phase = Design::GRID_POINTS;
}

void TwoStageT60Filter::searchPointStep(Design& d){
  const float low = -(float)GRID_OCTAVES, high = low + uniformStep * (uniformPoints - 1);
  const size_t n = d.searchN;
  float* u = d.searchU;
  if(n < TAIL){
    u[n] = low - (float)(1u << (TAIL - 1 - n));
    d.searchY[n] = responseDb(d, warpedT2(u[n]), d.searchV);
  }else if(n < TAIL + uniformPoints){
    u[n] = low + uniformStep * (n - TAIL);
    d.searchY[n] = responseDb(d, d.searchT2, d.searchV);
    d.searchT2 *= d.searchStep;
  }else{
    u[n] = high + (float)(1u << (n - TAIL - uniformPoints));
    d.searchY[n] = responseDb(d, warpedT2(u[n]), d.searchV);
  }
  if(++d.searchN == uniformPoints + 2 * TAIL){
    d.searchTop = d.searchY[0];
    d.searchI = 0;
    d.phase = Design::SCAN;
  }
}

bool TwoStageT60Filter::searched(const Design& d, size_t i) const {
  return std::max(d.searchY[i], d.searchY[i + 1]) + GRID_SLACK * d.searchTotal > LIMIT_DB;
}

void TwoStageT60Filter::searchIntervalStep(Design& d){
  const size_t i = d.searchI;
  const float* u = d.searchU;
  const float* y = d.searchY;
  const float* v = d.searchV;
  const float slack = GRID_SLACK * d.searchTotal;
  float peak = std::max(y[i], y[i + 1]), at = y[i] > y[i + 1] ? u[i] : u[i + 1];
  if(peak + slack > LIMIT_DB){
    float lo = u[i], hi = u[i + 1];
    float a = hi - GOLDEN * (hi - lo), b = lo + GOLDEN * (hi - lo);
    float ya = responseDb(d, warpedT2(a), v), yb = responseDb(d, warpedT2(b), v);
    for(size_t it = 0; it < GOLDEN_STEPS; ++it){
      if(ya > yb){
        hi = b; b = a; yb = ya;
        a = hi - GOLDEN * (hi - lo);
        ya = responseDb(d, warpedT2(a), v);
      }else{
        lo = a; a = b; ya = yb;
        b = lo + GOLDEN * (hi - lo);
        yb = responseDb(d, warpedT2(b), v);
      }
    }
    if(std::max(ya, yb) > peak){
      peak = std::max(ya, yb);
      at = ya > yb ? a : b;
    }
  }
  d.searchTop = std::max(d.searchTop, peak);
  if(peak > LIMIT_DB){
    const float t2 = warpedT2(at);
    size_t hi = 0;
    while(hi + 1 < BANDS && t2 * bandInv[hi] > 1.0f)
      ++hi;
    const size_t lo = hi > 0 && t2 * bandInv[hi] < 1.0f ? hi - 1 : hi;
    d.over[lo] = std::max(d.over[lo], peak);
    d.over[hi] = std::max(d.over[hi], peak);
  }
  if(++d.searchI + 1 >= d.searchN)
    d.phase = d.searchThen;
}

void TwoStageT60Filter::limitEnd(Design& d){
  memcpy(d.gains, d.best, sizeof(d.best));
  // a fit that diverged (a loop losing far more than 60 dB a pass in some band) takes the shelf alone
  bool finite = is_finite(d.lowest);
  for(size_t k = 0; k < BANDS; ++k)
    finite = finite && is_finite(d.gains[k]);
  if(finite && d.lowest <= LIMIT_DB)
    return;
  float v[BANDS], err = 0;
  for(size_t k = 0; k < BANDS && finite; ++k)
    v[k] = v2(d.gains[k]);
  // a NaN or inf error counts as the worst: is_finite(), as under -ffast-math a max can drop NaN
  for(size_t i = 0; i < BANDS && finite; ++i){
    float e = fabsf(responseDb(d, bandG[i] * bandG[i], v) - d.lowest - d.target[i]);
    finite = is_finite(e);
    err = std::max(err, e);
  }
  if(finite && err < d.shelfOnly){
    const float scale = exp10f(-d.lowest / 20.0f);
    d.shelf[0] *= scale;
    d.shelf[1] *= scale;
  }else{
    memset(d.gains, 0, sizeof(d.gains));
  }
}

void TwoStageT60Filter::designStart(Design& d){
  for(size_t k = 0; k < BANDS; ++k)
    d.target[k] = gainDb(t60s[k], delay, sr);
  ShelfT60Filter::designShelf(d.shelf, exp10f(d.target[0] / 20.0f),
                              exp10f(d.target[BANDS - 1] / 20.0f), crossover, sr);
  float* r = d.residual;
  for(size_t i = 0; i < BANDS; ++i)
    r[i] = d.target[i] - 20.0f * log10f(firstOrderMagnitude(d.shelf, phis[i]));
  fitStart(d, Design::BOUND);
}

void TwoStageT60Filter::designBound(Design& d){
  // the shelf is monotonic, a cut never above 0 dB, a boost never above its gain
  float bound = std::max(d.target[0], d.target[BANDS - 1]);
  for(size_t k = 0; k < BANDS; ++k)
    bound += std::max(d.gains[k], 0.0f);
  if(limited && bound > LIMIT_DB)
    searchStart(d, Design::FIRST_TOP);
  else
    d.phase = Design::FINISH;
}

size_t TwoStageT60Filter::actionCost(const Design& d) const {
  switch(d.phase){
  case Design::START:
    return START_COST;
  case Design::FIT_COLUMN:
    return COLUMN_COST;
  case Design::FIT_SOLVE:
    return SOLVE_COST;
  case Design::BOUND:
  case Design::LIMIT_SEARCH:
    return SEARCH_COST;
  case Design::GRID_POINTS:
    return RESPONSE_COST;
  case Design::SCAN:
    return searched(d, d.searchI) ? GOLDEN_COST : SCAN_COST;
  case Design::LIMIT_END:
    return BANDS * (RESPONSE_COST + LOG_COST);
  default:
    return 0;
  }
}

void TwoStageT60Filter::work(Design& d, size_t budget){
  size_t spent = 0;
  while(d.phase != Design::FINISH){
    const size_t cost = actionCost(d);
    if(spent > 0 && spent + cost > budget)
      break;
    spent += cost;
    d.logs = 0;
    switch(d.phase){
    case Design::START:
      designStart(d);
      break;
    case Design::FIT_COLUMN:
      fitColumnStep(d);
      break;
    case Design::FIT_SOLVE:
      fitSolveStep(d);
      break;
    case Design::BOUND:
      designBound(d);
      break;
    case Design::GRID_POINTS:
      searchPointStep(d);
      break;
    case Design::SCAN:
      searchIntervalStep(d);
      break;
    case Design::FIRST_TOP:
      if(d.searchTop > LIMIT_DB){
        float s = 0;
        for(size_t i = 0; i < BANDS; ++i)
          s = std::max(s, fabsf(d.residual[i]));
        d.shelfOnly = s;
        memcpy(d.best, d.gains, sizeof(d.best));
        d.lowest = d.searchTop;
        d.limitPass = 0;
        d.phase = Design::LIMIT_LOOP;
      }else{
        d.phase = Design::FINISH;
      }
      break;
    case Design::LIMIT_LOOP:
      if(d.searchTop > LIMIT_DB && d.limitPass < LIMIT_PASSES){
        for(size_t i = 0; i < BANDS; ++i)
          d.residual[i] -= d.over[i];
        fitStart(d, Design::LIMIT_SEARCH);
      }else{
        d.phase = Design::LIMIT_END;
      }
      break;
    case Design::LIMIT_SEARCH:
      searchStart(d, Design::LIMIT_CHECK);
      break;
    case Design::LIMIT_CHECK:
      if(d.searchTop < d.lowest){
        d.lowest = d.searchTop;
        memcpy(d.best, d.gains, sizeof(d.best));
      }
      ++d.limitPass;
      d.phase = Design::LIMIT_LOOP;
      break;
    case Design::LIMIT_END:
      limitEnd(d);
      d.phase = Design::FINISH;
      break;
    default:
      d.phase = Design::FINISH;
      break;
    }
    spent += d.logs * LOG_COST;
  }
}

void TwoStageT60Filter::commit(const Design& d, bool snap){
  job = NULL;
  memcpy(shelfTgt, d.shelf, sizeof(shelfTgt));
  memcpy(bandGains, d.gains, sizeof(bandGains));
  // a fit that diverged (bands far more than 60 dB a pass apart, limited or not: gains of thousands of dB,
  // or NaN) leaves the shelf alone; |g| <= MAX_BAND_DB on the bits, as under -ffast-math a float compare can let
  // NaN through
  bool sane = true;
  for(size_t k = 0; k < BANDS; ++k)
    sane = sane && fabs_below(bandGains[k], nextafterf(MAX_BAND_DB, FLT_MAX));
  if(!sane)
    memset(bandGains, 0, sizeof(bandGains));
  for(size_t k = 0; k < BANDS; ++k)
    sectionParams(eqTarget + 2 * k, bandGains[k]);
  if(snap || ramp == 0){
    endRamp();
  }else{
    float scale = 1.0f / ramp;
    for(size_t i = 0; i < 2 * BANDS; ++i)
      eqInc[i] = (eqTarget[i] - eqParams[i]) * scale;
    for(size_t i = 0; i < 3; ++i)
      shelfInc[i] = (shelfTgt[i] - shelfCur[i]) * scale;
    remaining = ramp;
    chunkLeft = 0;
  }
}

void TwoStageT60Filter::design(bool snap){
  Design d;
  memcpy(d.gains, bandGains, sizeof(d.gains));
  d.phase = Design::START;
  job = &d;
  work(d, SIZE_MAX);
  commit(d, snap);
}

void TwoStageT60Filter::endRamp(){
  memcpy(shelfCur, shelfTgt, sizeof(shelfTgt));
  memcpy(eqParams, eqTarget, sizeof(eqTarget));
  for(size_t k = 0; k < BANDS; ++k)
    sectionCoefficients(k, eqParams + 2 * k, eqCoeffs + STAGE * k);
  remaining = 0;
  chunkLeft = 0;
}

void TwoStageT60Filter::startChunk(size_t len){
  const bool last = len == remaining;
  const float scale = 1.0f / len;
  for(size_t k = 0; k < BANDS; ++k){
    float* p = eqParams + 2 * k;
    if(last){
      p[0] = eqTarget[2 * k];
      p[1] = eqTarget[2 * k + 1];
    }else{
      p[0] += eqInc[2 * k] * len;
      p[1] += eqInc[2 * k + 1] * len;
    }
    float* end = eqEnd + STAGE * k;
    sectionCoefficients(k, p, end);
    for(size_t i = 0; i < STAGE; ++i)
      eqDc[STAGE * k + i] = (end[i] - eqCoeffs[STAGE * k + i]) * scale;
  }
  chunkLeft = len;
}

TwoStageT60Filter::TwoStageT60Filter(float sr, float delay, const float* bands, float crossover)
  : T60Filter(sr, delay), crossover(clampCrossover(crossover, sr)) {
  for(size_t k = 0; k < BANDS; ++k)
    t60s[k] = bands[k];
  init();
  design(true);
}

void TwoStageT60Filter::beginT60(const float* bands, float samples, Design* work){
  delay = samples;
  memcpy(t60s, bands, sizeof(t60s));
  memcpy(work->gains, bandGains, sizeof(work->gains));
  work->phase = Design::START;
  job = work;
}

bool TwoStageT60Filter::designStep(size_t budget){
  if(job == NULL)
    return true;
  work(*job, budget);
  if(job->phase != Design::FINISH)
    return false;
  commit(*job, false);
  return true;
}

float TwoStageT60Filter::getMagnitude(float hz) const {
  float db = 20.0f * log10f(firstOrderMagnitude(shelfTgt, phi(2.0f * float(M_PI) * hz / sr)));
  for(size_t k = 0; k < BANDS; ++k)
    db += peakDb(warped(hz, k), v2(bandGains[k]), bandGains[k] < 0);
  return exp10f(db / 20.0f);
}

void TwoStageT60Filter::process(float* input, float* output, size_t len){
  size_t n = 0;
  while(remaining > 0 && n < len){
    if(chunkLeft == 0)
      startChunk(std::min(remaining, RAMP_CHUNK));
    size_t m = std::min(len - n, chunkLeft);
    firstOrder(input + n, output + n, m, shelfCur, shelfInc, shelfState);
    for(size_t k = 0; k < BANDS; k += 2)
      sectionPair<true>(output + n, m, eqCoeffs + STAGE * k, eqDc + STAGE * k, eqState + 2 * k, bandG2 + k);
    chunkLeft -= m;
    remaining -= m;
    if(chunkLeft == 0)
      memcpy(eqCoeffs, eqEnd, sizeof(eqEnd));
    if(remaining == 0)
      endRamp();
    n += m;
  }
  if(n < len){
    firstOrder(input + n, output + n, len - n, shelfCur, NULL, shelfState);
    for(size_t k = 0; k < BANDS; k += 2)
      sectionPair<false>(output + n, len - n, eqCoeffs + STAGE * k, NULL, eqState + 2 * k, bandG2 + k);
  }
}

TwoStageT60Filter* TwoStageT60Filter::create(float sr, float delay, const float* bands, float crossover){
  ASSERT(sr > 2.0f * getBandFrequency(BANDS - 1), "sample rate too low for the 16 kHz band");
  return new TwoStageT60Filter(sr, delay, bands, crossover);
}

void TwoStageT60Filter::destroy(TwoStageT60Filter* obj){
  delete obj;
}
