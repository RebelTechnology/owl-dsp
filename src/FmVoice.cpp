// Ports msfa's DX7 laws and tables, under the Apache License 2.0; see THIRD-PARTY-LICENSES.
#include "FmVoice.h"

FmSineTable* FmSineTable::create(){
  float* t = new float[SIZE + 1];
  for(int i = 0; i <= SIZE; ++i)
    t[i] = sinf(2 * (float)M_PI * (float)i / SIZE);
  t[0] = t[SIZE] = 0;
  t[SIZE / 2] = 0;
  t[SIZE / 4] = 1;
  t[3 * SIZE / 4] = -1;
  return new FmSineTable(t);
}

void FmSineTable::destroy(FmSineTable* obj){
  if(obj)
    delete[] obj->table;
  delete obj;
}

const FmAlgo::Routing& FmAlgo::routing(int alg){
  static const Routing table[ALGORITHMS] = {
    {{0x02, 0x00, 0x08, 0x10, 0x20, 0x00}, 0x05, 6, 6}, // 1
    {{0x02, 0x00, 0x08, 0x10, 0x20, 0x00}, 0x05, 2, 2}, // 2
    {{0x02, 0x04, 0x00, 0x10, 0x20, 0x00}, 0x09, 6, 6}, // 3
    {{0x02, 0x04, 0x00, 0x10, 0x20, 0x00}, 0x09, 6, 4}, // 4
    {{0x02, 0x00, 0x08, 0x00, 0x20, 0x00}, 0x15, 6, 6}, // 5
    {{0x02, 0x00, 0x08, 0x00, 0x20, 0x00}, 0x15, 6, 5}, // 6
    {{0x02, 0x00, 0x18, 0x00, 0x20, 0x00}, 0x05, 6, 6}, // 7
    {{0x02, 0x00, 0x18, 0x00, 0x20, 0x00}, 0x05, 4, 4}, // 8
    {{0x02, 0x00, 0x18, 0x00, 0x20, 0x00}, 0x05, 2, 2}, // 9
    {{0x02, 0x04, 0x00, 0x30, 0x00, 0x00}, 0x09, 3, 3}, // 10
    {{0x02, 0x04, 0x00, 0x30, 0x00, 0x00}, 0x09, 6, 6}, // 11
    {{0x02, 0x00, 0x38, 0x00, 0x00, 0x00}, 0x05, 2, 2}, // 12
    {{0x02, 0x00, 0x38, 0x00, 0x00, 0x00}, 0x05, 6, 6}, // 13
    {{0x02, 0x00, 0x08, 0x30, 0x00, 0x00}, 0x05, 6, 6}, // 14
    {{0x02, 0x00, 0x08, 0x30, 0x00, 0x00}, 0x05, 2, 2}, // 15
    {{0x16, 0x00, 0x08, 0x00, 0x20, 0x00}, 0x01, 6, 6}, // 16
    {{0x16, 0x00, 0x08, 0x00, 0x20, 0x00}, 0x01, 2, 2}, // 17
    {{0x0e, 0x00, 0x00, 0x10, 0x20, 0x00}, 0x01, 3, 3}, // 18
    {{0x02, 0x04, 0x00, 0x20, 0x20, 0x00}, 0x19, 6, 6}, // 19
    {{0x04, 0x04, 0x00, 0x30, 0x00, 0x00}, 0x0b, 3, 3}, // 20
    {{0x04, 0x04, 0x00, 0x20, 0x20, 0x00}, 0x1b, 3, 3}, // 21
    {{0x02, 0x00, 0x20, 0x20, 0x20, 0x00}, 0x1d, 6, 6}, // 22
    {{0x00, 0x04, 0x00, 0x20, 0x20, 0x00}, 0x1b, 6, 6}, // 23
    {{0x00, 0x00, 0x20, 0x20, 0x20, 0x00}, 0x1f, 6, 6}, // 24
    {{0x00, 0x00, 0x00, 0x20, 0x20, 0x00}, 0x1f, 6, 6}, // 25
    {{0x00, 0x04, 0x00, 0x30, 0x00, 0x00}, 0x0b, 6, 6}, // 26
    {{0x00, 0x04, 0x00, 0x30, 0x00, 0x00}, 0x0b, 3, 3}, // 27
    {{0x02, 0x00, 0x08, 0x10, 0x00, 0x00}, 0x25, 5, 5}, // 28
    {{0x00, 0x00, 0x08, 0x00, 0x20, 0x00}, 0x17, 6, 6}, // 29
    {{0x00, 0x00, 0x08, 0x10, 0x00, 0x00}, 0x27, 5, 5}, // 30
    {{0x00, 0x00, 0x00, 0x00, 0x20, 0x00}, 0x1f, 6, 6}, // 31
    {{0x00, 0x00, 0x00, 0x00, 0x00, 0x00}, 0x3f, 6, 6}, // 32
  };
  return table[alg & (ALGORITHMS - 1)];
}

int FmAlgo::carrierCount(int alg){
  int c = 0;
  for(int k = 0; k < OPS; ++k)
    c += (routing(alg).carriers >> k) & 1;
  return c;
}

FmAlgo::FmAlgo(float* const* bufs, float* sum, size_t bs): sum(sum), blockSize(bs){
  for(int k = 0; k < OPS; ++k)
    buf[k] = bufs[k];
  reset();
}

FmAlgo* FmAlgo::create(size_t blockSize){
  blockSize = blockSize ? blockSize : 1;
  float* bufs[OPS];
  for(int k = 0; k < OPS; ++k)
    bufs[k] = new float[blockSize];
  return new FmAlgo(bufs, new float[blockSize], blockSize);
}

void FmAlgo::destroy(FmAlgo* obj){
  for(int k = 0; k < OPS; ++k)
    delete[] obj->buf[k];
  delete[] obj->sum;
  delete obj;
}

void FmAlgo::process(FmOperator* ops, const FmSineTable* t, const float* g0, const float* g1,
                     const float* a0, const float* a1, float f0, float f1, float* out, size_t n){
  if(n == 0)
    return;
  const Routing& r = routing(alg);
  if(r.fbFrom != r.fbTo){
    processSampleMajor(ops, t, g0, g1, a0, a1, f0, f1, out, n);
    return;
  }
  uint8_t live = 0;
  for(int k = OPS - 1; k >= 0; --k){
    if(g0[k] < GAIN_THRESHOLD && g1[k] < GAIN_THRESHOLD){
      memset(buf[k], 0, n * sizeof(float));
      ops[k].phase += ops[k].inc * (uint32_t)n;
      if(k + 1 == r.fbTo)
        reset();
      continue;
    }
    live |= 1 << k;
    const float* mod = NULL;
    uint8_t m = r.mod[k] & live;
    if(m){
      int first = 1;
      for(int j = k + 1; j < OPS; ++j){
        if(m & (1 << j)){
          if(first)
            memcpy(sum, buf[j], n * sizeof(float));
          else
            for(size_t i = 0; i < n; ++i)
              sum[i] += buf[j][i];
          first = 0;
        }
      }
      mod = sum;
    }
    if(k + 1 == r.fbTo && (f0 > 0 || f1 > 0)){
      if(oversample)
        ops[k].renderFeedback2x(t, buf[k], mod, a0[k], a1[k], g0[k], g1[k], f0, f1, fb, hb, n);
      else
        ops[k].renderFeedback(t, buf[k], mod, a0[k], a1[k], g0[k], g1[k], f0, f1, fb, n);
    }else{
      ops[k].render(t, buf[k], mod, a0[k], a1[k], g0[k], g1[k], n);
      if(k + 1 == r.fbTo){
        float prev = n > 1 ? buf[k][n - 2] : fb[oversample ? 3 : 1];
        if(oversample){
          // the 2x loop's four half-samples, each output held for two
          fb[0] = fb[1] = prev;
          fb[2] = fb[3] = buf[k][n - 1];
          hb.reset();
        }else{
          fb[0] = prev;
          fb[1] = buf[k][n - 1];
        }
      }
    }
  }
  memset(out, 0, n * sizeof(float));
  for(int k = 0; k < OPS; ++k)
    if((r.carriers & live) & (1 << k))
      for(size_t i = 0; i < n; ++i)
        out[i] += buf[k][i];
}

void FmAlgo::processSampleMajor(FmOperator* ops, const FmSineTable* t, const float* g0, const float* g1,
                                const float* a0, const float* a1, float f0, float f1, float* out, size_t n){
  const Routing& r = routing(alg);
  float g[OPS], dg[OPS], a[OPS], da[OPS];
  uint8_t live = 0;
  for(int k = 0; k < OPS; ++k){
    g[k] = g0[k];
    dg[k] = (g1[k] - g0[k]) / n;
    a[k] = a0[k];
    da[k] = (a1[k] - a0[k]) / n;
    if(g0[k] >= GAIN_THRESHOLD || g1[k] >= GAIN_THRESHOLD)
      live |= 1 << k;
  }
  if(!(live & (1 << (r.fbFrom - 1))))
    fb[0] = fb[1] = 0;
  float f = f0 * 0.5f, df = (f1 - f0) / n * 0.5f;
  for(size_t i = 0; i < n; ++i){
    float y[OPS];
    f += df;
    for(int k = OPS - 1; k >= 0; --k){
      g[k] += dg[k];
      a[k] += da[k];
      if(!(live & (1 << k))){
        ops[k].phase += ops[k].inc;
        y[k] = 0;
        continue;
      }
      uint8_t m = r.mod[k] & live;
      float pm = 0;
      if(m){
        float s = 0;
        for(int j = k + 1; j < OPS; ++j)
          if(m & (1 << j))
            s += y[j];
        pm = a[k] * s;
      }
      if(k + 1 == r.fbTo)
        pm += f * (fb[0] + fb[1]);
      y[k] = ops[k].tick(t, pm, g[k]);
    }
    fb[0] = fb[1];
    fb[1] = y[r.fbFrom - 1];
    float s = 0;
    for(int k = 0; k < OPS; ++k){
      buf[k][i] = y[k];
      if((r.carriers & live) & (1 << k))
        s += y[k];
    }
    out[i] = s;
  }
}

void FmEnvelope::advance(int i){
  ix = i;
  if(ix < 4){
    target = targetLevel(levels[ix], outLevel);
    rising = target > level;
    inc = rateIncrement(rates[ix], rateScaling);
  }
}

int FmEnvelope::scaleOutputLevel(int l){
  static const uint8_t low[20] = {0, 5, 9, 13, 17, 20, 23, 25, 27, 29,
                                  31, 33, 35, 37, 39, 41, 42, 43, 45, 46};
  l = l < 0 ? 0 : l > 99 ? 99 : l;
  return l >= 20 ? 28 + l : low[l];
}

float FmEnvelope::targetLevel(int l, int outLevel){
  int t = ((scaleOutputLevel(l) >> 1) << 6) + outLevel - 4256;
  return t < FLOOR ? FLOOR : (float)t;
}

float FmEnvelope::rateIncrement(int r, int rs){
  int q = ((r * 41) >> 6) + rs;
  q = q > 63 ? 63 : q < 0 ? 0 : q;
  return (float)(4 + (q & 3)) * (float)(1 << (q >> 2)) * (1.0f / 256);
}

void FmEnvelope::setup(const uint8_t r[4], const uint8_t l[4], int out, int rs){
  for(int i = 0; i < 4; ++i){
    rates[i] = r[i];
    levels[i] = l[i];
  }
  outLevel = out;
  rateScaling = rs;
  if(ix < 4)
    advance(ix);
}

float FmEnvelope::process(size_t n){
  if(ix < 3 || (ix < 4 && !down)){
    float s = (float)n * timeScale;
    if(rising){
      if(level < 1716)
        level = 1716;
      level += floorf(17 - level * (1.0f / UNITS_PER_OCTAVE)) * inc * s;
      if(level >= target){
        level = target;
        advance(ix + 1);
      }
    }else{
      level -= inc * s;
      if(level <= target){
        level = target;
        advance(ix + 1);
      }
    }
  }
  return level;
}

void FmPitchEnvelope::advance(int i){
  ix = i;
  if(ix < 4){
    target = octaves(levels[ix]);
    rising = target > level;
    inc = rateOctaves(rates[ix]);
  }
}

float FmPitchEnvelope::octaves(int l){
  static const int8_t table[100] = {
    -128, -116, -104, -95, -85, -76, -68, -61, -56, -52, -49, -46, -43,
    -41, -39, -37, -35, -33, -32, -31, -30, -29, -28, -27, -26, -25, -24,
    -23, -22, -21, -20, -19, -18, -17, -16, -15, -14, -13, -12, -11, -10,
    -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
    11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27,
    28, 29, 30, 31, 32, 33, 34, 35, 38, 40, 43, 46, 49, 53, 58, 65, 73,
    82, 92, 103, 115, 127};
  l = l < 0 ? 0 : l > 99 ? 99 : l;
  return table[l] * (1.0f / 32);
}

float FmPitchEnvelope::rateOctaves(int r){
  static const uint8_t table[100] = {
    1, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12,
    12, 13, 13, 14, 14, 15, 16, 16, 17, 18, 18, 19, 20, 21, 22, 23, 24,
    25, 26, 27, 28, 30, 31, 33, 34, 36, 37, 38, 39, 41, 42, 44, 46, 47,
    49, 51, 53, 54, 56, 58, 60, 62, 64, 66, 68, 70, 72, 74, 76, 79, 82,
    85, 88, 91, 94, 98, 102, 106, 110, 115, 120, 125, 130, 135, 141, 147,
    153, 159, 165, 171, 178, 185, 193, 202, 211, 232, 243, 254, 255};
  r = r < 0 ? 0 : r > 99 ? 99 : r;
  return table[r] * (1.0f / 21.3f);
}

void FmPitchEnvelope::setup(const uint8_t r[4], const uint8_t l[4]){
  for(int i = 0; i < 4; ++i){
    rates[i] = r[i];
    levels[i] = l[i];
  }
}

float FmPitchEnvelope::process(size_t n){
  if(ix < 3 || (ix < 4 && !down)){
    float step = inc * perSample * n;
    if(rising){
      level += step;
      if(level >= target){
        level = target;
        advance(ix + 1);
      }
    }else{
      level -= step;
      if(level <= target){
        level = target;
        advance(ix + 1);
      }
    }
  }
  return level;
}

void FmPatch::init(){
  memset(this, 0, sizeof(*this));
  for(int k = 0; k < 6; ++k){
    FmOperatorParams& o = op[k];
    for(int i = 0; i < 4; ++i){
      o.rate[i] = 99;
      o.level[i] = i < 3 ? 99 : 0;
    }
    o.breakPoint = 39;
    o.outputLevel = k == 0 ? 99 : 0;
    o.coarse = 1;
    o.detune = 7;
  }
  for(int i = 0; i < 4; ++i){
    pitchRate[i] = 99;
    pitchLevel[i] = 50;
  }
  oscSync = 1;
  lfoSpeed = 35;
  lfoSync = 1;
  transpose = 24;
  memcpy(name, "INIT VOICE", 11);
}

float FmLfo::rateHz(int s){
  s = s < 0 ? 0 : s > 99 ? 99 : s;
  int q = s == 0 ? 1 : (165 * s) >> 6;
  q *= q < 160 ? 11 : 11 + ((q - 160) >> 4);
  return (float)q * (25190424.0f / 4294967296.0f);
}

void FmLfo::delayRates(int d, float rates[2]){
  int a = 99 - (d < 0 ? 0 : d > 99 ? 99 : d);
  if(a == 99){
    rates[0] = rates[1] = 0;
    return;
  }
  a = (16 + (a & 15)) << (1 + (a >> 4));
  int a2 = a & 0xff80;
  a2 = a2 < 0x80 ? 0x80 : a2;
  rates[0] = (float)a * (25190424.0f / 4294967296.0f);
  rates[1] = (float)a2 * (25190424.0f / 4294967296.0f);
}

float FmLfo::delaySeconds(int d){
  float r[2];
  delayRates(d, r);
  return r[0] > 0 ? 0.5f / r[0] + 0.5f / r[1] : 0;
}

int FmLfo::pitchSens(int pms){
  static const uint8_t table[8] = {0, 10, 20, 33, 55, 92, 153, 255};
  return table[pms & 7];
}

float FmLfo::pitchDepth(int pmd, int pms){
  pmd = pmd < 0 ? 0 : pmd > 99 ? 99 : pmd;
  return (float)((pmd * 165) >> 6) * (float)pitchSens(pms) * (0.5f / 32768);
}

float FmLfo::ampDepth(int amd, int ams){
  static const float scale[4] = {0, 0.25f, 0.5f, 1};
  amd = amd < 0 ? 0 : amd > 99 ? 99 : amd;
  return (float)((amd * 165) >> 6) * (1.0f / 255) * AM_FULL * scale[ams & 3];
}

void FmLfo::setup(int speed, int delay, int w, bool keySync){
  perSample = rateHz(speed) / sr;
  delayRates(delay, delayRate);
  wave = (uint8_t)(w < 0 ? 0 : w > 5 ? 5 : w);
  sync = keySync;
}

void FmLfo::process(size_t n){
  uint32_t step = (uint32_t)(perSample * (float)n * 4294967296.0f);
  phase += step;
  float u = (float)phase * (1.0f / 4294967296.0f);
  uint32_t q = phase ^ (1u << 31);
  switch(wave){
  case TRIANGLE:
    value = phase < (1u << 31) ? 2 * u : 2 - 2 * u;
    break;
  case SAW_DOWN:
    value = 1 - (float)q * (1.0f / 4294967296.0f);
    break;
  case SAW_UP:
    value = (float)q * (1.0f / 4294967296.0f);
    break;
  case SQUARE:
    value = phase < (1u << 31) ? 1 : 0;
    break;
  case SINE:
    value = 0.5f + 0.5f * sinf(2 * (float)M_PI * u);
    break;
  default:
    if(phase < step)
      rnd = (uint8_t)(rnd * 179 + 17);
    value = (float)((rnd ^ 0x80) + 1) * (1.0f / 256);
    break;
  }
  if(delayPos < 1){
    float t = (float)n / sr;
    delayPos += (delayPos < 0.5f ? delayRate[0] : delayRate[1]) * t;
    delayGain = delayPos < 0.5f ? 0 : delayPos < 1 ? 2 * delayPos - 1 : 1;
  }else{
    delayGain = 1;
  }
}

uint8_t FmSysex::checksum(const uint8_t* data, size_t n){
  unsigned s = 0;
  for(size_t i = 0; i < n; ++i)
    s += data[i];
  return (uint8_t)((128 - (s & 127)) & 127);
}

void FmSysex::readVced(const uint8_t* v, FmPatch& p){
  p.init();
  for(int s = 0; s < 6; ++s){
    const uint8_t* d = v + 21 * s;
    FmOperatorParams& o = p.op[5 - s];
    for(int i = 0; i < 4; ++i){
      o.rate[i] = clamp(d[i], 99);
      o.level[i] = clamp(d[4 + i], 99);
    }
    o.breakPoint = clamp(d[8], 99);
    o.leftDepth = clamp(d[9], 99);
    o.rightDepth = clamp(d[10], 99);
    o.leftCurve = clamp(d[11], 3);
    o.rightCurve = clamp(d[12], 3);
    o.rateScaling = clamp(d[13], 7);
    o.ampModSens = clamp(d[14], 3);
    o.velocitySens = clamp(d[15], 7);
    o.outputLevel = clamp(d[16], 99);
    o.fixed = clamp(d[17], 1);
    o.coarse = clamp(d[18], 31);
    o.fine = clamp(d[19], 99);
    o.detune = clamp(d[20], 14);
  }
  for(int i = 0; i < 4; ++i){
    p.pitchRate[i] = clamp(v[126 + i], 99);
    p.pitchLevel[i] = clamp(v[130 + i], 99);
  }
  p.algorithm = clamp(v[134], 31);
  p.feedback = clamp(v[135], 7);
  p.oscSync = clamp(v[136], 1);
  p.lfoSpeed = clamp(v[137], 99);
  p.lfoDelay = clamp(v[138], 99);
  p.lfoPitchDepth = clamp(v[139], 99);
  p.lfoAmpDepth = clamp(v[140], 99);
  p.lfoSync = clamp(v[141], 1);
  p.lfoWave = clamp(v[142], 5);
  p.pitchModSens = clamp(v[143], 7);
  p.transpose = clamp(v[144], 48);
  readName(v + 145, p);
}

void FmSysex::unpack(const uint8_t* b, FmPatch& p){
  uint8_t v[VCED_SIZE];
  for(int s = 0; s < 6; ++s){
    const uint8_t* d = b + 17 * s;
    uint8_t* o = v + 21 * s;
    memcpy(o, d, 11);
    o[11] = d[11] & 3;
    o[12] = (d[11] >> 2) & 3;
    o[13] = d[12] & 7;
    o[20] = (d[12] >> 3) & 15;
    o[14] = d[13] & 3;
    o[15] = (d[13] >> 2) & 7;
    o[16] = d[14];
    o[17] = d[15] & 1;
    o[18] = (d[15] >> 1) & 31;
    o[19] = d[16];
  }
  memcpy(v + 126, b + 102, 9);
  v[135] = b[111] & 7;
  v[136] = (b[111] >> 3) & 1;
  memcpy(v + 137, b + 112, 4);
  v[141] = b[116] & 1;
  v[142] = (b[116] >> 1) & 7;
  v[143] = (b[116] >> 4) & 7;
  memcpy(v + 144, b + 117, 11);
  readVced(v, p);
}

int FmSysex::parse(const uint8_t* msg, size_t len, FmPatch* patches, int max){
  if(len < 6 || msg[0] != 0xf0 || msg[1] != 0x43 || (msg[2] & 0xf0) != 0 || max < 1)
    return 0;
  if(msg[3] == 0x00 && msg[4] == 0x01 && msg[5] == 0x1b){
    if(len != VOICE_SIZE || msg[VOICE_SIZE - 1] != 0xf7 ||
       checksum(msg + 6, VCED_SIZE) != msg[6 + VCED_SIZE])
      return 0;
    readVced(msg + 6, patches[0]);
    return 1;
  }
  if(msg[3] == 0x09 && msg[4] == 0x20 && msg[5] == 0x00){
    if(len != BANK_SIZE || msg[BANK_SIZE - 1] != 0xf7 ||
       checksum(msg + 6, 32 * PACKED_SIZE) != msg[6 + 32 * PACKED_SIZE])
      return 0;
    int n = max < 32 ? max : 32;
    for(int i = 0; i < n; ++i)
      unpack(msg + 6 + PACKED_SIZE * i, patches[i]);
    return n;
  }
  return 0;
}

void FmSysex::readName(const uint8_t* s, FmPatch& p){
  for(int i = 0; i < 10; ++i)
    p.name[i] = s[i] >= 32 && s[i] <= 126 ? (char)s[i] : ' ';
  p.name[10] = 0;
}

FmVoice::FmVoice(float sr, size_t bs, FmSineTable* table, bool ownTable, FmAlgo* algo)
  : sr(sr), blockSize(bs), table(table), ownTable(ownTable), algo(algo), lfo(sr){
  algo->setFeedbackOversampling(true);
  limit = sr / 2;
  for(int k = 0; k < OPS; ++k){
    env[k].setSampleRate(sr);
    baseHz[k] = 0;
    amDepth[k] = 0;
  }
  penv.setSampleRate(sr);
  patch.init();
  setPatch(patch);
  reset();
}

int FmVoice::scaleCurve(int group, int depth, int curve){
  static const uint8_t expScale[33] = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 14, 16, 19, 23, 27, 33, 39, 47, 56, 66,
    80, 94, 110, 126, 142, 158, 174, 190, 206, 222, 238, 250};
  int s;
  if(curve == 0 || curve == 3)
    s = (group * depth * 329) >> 12;
  else
    s = (expScale[group > 32 ? 32 : group] * depth * 329) >> 15;
  return curve < 2 ? -s : s;
}

FmVoice* FmVoice::create(float sr, size_t blockSize, FmSineTable* shared){
  blockSize = blockSize ? blockSize : 1;
  FmSineTable* table = shared ? shared : FmSineTable::create();
  return new FmVoice(sr, blockSize, table, shared == NULL, FmAlgo::create(blockSize));
}

void FmVoice::destroy(FmVoice* obj){
  FmAlgo::destroy(obj->algo);
  if(obj->ownTable)
    FmSineTable::destroy(obj->table);
  delete obj;
}

int FmVoice::levelScaling(int n, const FmOperatorParams& o){
  int offset = n - o.breakPoint - 17;
  if(offset >= 0)
    return scaleCurve(offset / 3, o.rightDepth, o.rightCurve);
  return scaleCurve(-offset / 3, o.leftDepth, o.leftCurve);
}

int FmVoice::velocityScaling(int velocity, int sens){
  static const uint8_t table[64] = {
    0, 70, 86, 97, 106, 114, 121, 126, 132, 138, 142, 148, 152, 156, 160, 163,
    166, 170, 173, 174, 178, 181, 184, 186, 189, 190, 194, 196, 198, 200, 202,
    205, 206, 209, 211, 214, 216, 218, 220, 222, 224, 225, 227, 229, 230, 232,
    233, 235, 237, 238, 240, 241, 242, 243, 244, 246, 246, 248, 249, 250, 251,
    252, 253, 254};
  velocity = velocity < 0 ? 0 : velocity > 127 ? 127 : velocity;
  return ((sens * (table[velocity >> 1] - 239) + 7) >> 3) * 16;
}

int FmVoice::rateScaling(int n, int sens){
  int x = n / 3 - 7;
  x = x < 0 ? 0 : x > 31 ? 31 : x;
  return (sens * x) >> 3;
}

int FmVoice::operatorLevel(int n, int v, const FmOperatorParams& o){
  int l = FmEnvelope::scaleOutputLevel(o.outputLevel) + levelScaling(n, o);
  l = l > 127 ? 127 : l;
  l = l * 32 + velocityScaling(v, o.velocitySens);
  return l < 0 ? 0 : l;
}

float FmVoice::operatorFrequency(int n, const FmOperatorParams& o){
  if(o.fixed){
    float f = powf(10.0f, (float)(o.coarse & 3) + o.fine * 0.01f);
    if(o.detune > 7)
      f *= exp2f((o.detune - 7) * (13457.0f / 16777216.0f));
    return f;
  }
  float ratio = o.coarse ? (float)o.coarse : 0.5f;
  ratio *= 1 + o.fine * 0.01f;
  return 440.0f * exp2f((n - 69) * (1.0f / 12) + ((int)o.detune - 7) * (12606.0f / 16777216.0f)) * ratio;
}

void FmVoice::setPatch(const FmPatch& p){
  patch = p;
  algo->setAlgorithm(p.algorithm);
  fbScale = feedbackScale(p.feedback);
}

float FmVoice::feedbackIndexLimit(float k){
  if(k <= 1)
    return 0;
  float target = -FEEDBACK_HARMONIC_DB * (float)M_LN10 / 20 / k;
  float u = target < 1 ? std::min(0.95f, cbrtf(3 * target)) : 1 - 2 * expf(-2 * (target + 1));
  for(int i = 0; i < 6; ++i){
    float eta = 0.5f * logf((1 + u) / (1 - u)) - u;
    u -= (eta - target) * (1 - u * u) / (u * u);
    u = u < 1e-4f ? 1e-4f : u > 1 - 1e-7f ? 1 - 1e-7f : u;
  }
  return sqrtf((1 - u) * (1 + u));
}

void FmVoice::reset(){
  for(int k = 0; k < OPS; ++k){
    env[k].reset();
    ops[k].reset();
    gain[k] = 0;
    alpha[k] = FmAlgo::MOD_CYCLES;
  }
  fbFromPatch = true;
  algo->reset();
}

void FmVoice::noteOn(int n, int velocity){
  note = n + (int)patch.transpose - 24;
  for(int k = 0; k < OPS; ++k){
    const FmOperatorParams& o = patch.op[k];
    env[k].setup(o.rate, o.level, operatorLevel(note, velocity, o), rateScaling(note, o.rateScaling));
    env[k].keyOn();
    baseHz[k] = operatorFrequency(note, o);
    if(patch.oscSync)
      ops[k].reset();
  }
  penv.setup(patch.pitchRate, patch.pitchLevel);
  penv.keyOn();
  lfo.setup(patch.lfoSpeed, patch.lfoDelay, patch.lfoWave, patch.lfoSync);
  lfo.keyOn();
  pmDepth = FmLfo::pitchDepth(patch.lfoPitchDepth, patch.pitchModSens);
  for(int k = 0; k < OPS; ++k)
    amDepth[k] = FmLfo::ampDepth(patch.lfoAmpDepth, patch.op[k].ampModSens);
}

void FmVoice::noteOff(){
  for(int k = 0; k < OPS; ++k)
    env[k].keyOff();
  penv.keyOff();
}

bool FmVoice::isActive() const {
  uint8_t c = FmAlgo::routing(patch.algorithm).carriers;
  for(int k = 0; k < OPS; ++k)
    if((c >> k) & 1)
      if(env[k].isKeyDown() || env[k].getStage() < 4 || gain[k] >= FmAlgo::GAIN_THRESHOLD)
        return true;
  return false;
}

void FmVoice::generate(FloatArray output){
  float* out = output.getData();
  size_t len = output.getSize();
  while(len){
    size_t n = len < blockSize ? len : blockSize;
    block(out, n);
    out += n;
    len -= n;
  }
}

void FmVoice::block(float* out, size_t n){
  lfo.process(n);
  float shift = exp2f(penv.process(n) + bend * (1.0f / 12) + lfo.pitchOctaves(pmDepth));
  float hz[OPS], g1[OPS], a1[OPS];
  for(int k = 0; k < OPS; ++k){
    hz[k] = baseHz[k] * shift;
    ops[k].setFrequency(hz[k], sr);
    float l = env[k].process(n) - lfo.attenuation(amDepth[k]);
    g1[k] = l > FmEnvelope::FLOOR ? FmEnvelope::levelToGain(l) : 0;
  }
  const FmAlgo::Routing& r = FmAlgo::routing(patch.algorithm);
  if(fbFromPatch){
    fbNow = fbScale;
    fbFromPatch = false;
  }
  float fbCap = fbScale;
  if(fbMode == FEEDBACK_SPECTRUM_LIMIT && fbScale > 0 && limit > 0 && r.fbTo == r.fbFrom){
    float beta = 2 * (float)M_PI * fbScale * g1[r.fbTo - 1];
    float bmax = feedbackIndexLimit(limit / hz[r.fbTo - 1]);
    if(beta > bmax)
      fbCap = fbScale * bmax / beta;
  }
  float fb1 = fbCap;
  float reach[OPS];
  for(int k = OPS - 1; k >= 0; --k){
    float e = 0, ie = 0;
    for(int j = k + 1; j < OPS; ++j)
      if(((r.mod[k] >> j) & 1) && g1[j] >= FmAlgo::GAIN_THRESHOLD){
        e += reach[j];
        ie += 2 * (float)M_PI * FmAlgo::MOD_CYCLES * g1[j] * reach[j];
      }
    float ife = 0;
    if(k + 1 == r.fbTo && fbCap > 0)
      ife = 2 * (float)M_PI * fbCap * g1[r.fbFrom - 1] * hz[k];
    float s = 1;
    if(ife > 0)
      e += hz[k];
    if(limit > 0 && hz[k] + e + ie + ife > limit)
      s = ie + ife > 0 ? std::max(0.0f, std::min(1.0f, (limit - hz[k] - e) / (ie + ife))) : 1;
    a1[k] = FmAlgo::MOD_CYCLES * s;
    if(k + 1 == r.fbTo)
      fb1 = fbCap * s;
    reach[k] = hz[k] + e + s * (ie + ife);
  }
  algo->process(ops, table, gain, g1, alpha, a1, fbNow, fb1, out, n);
  for(int k = 0; k < OPS; ++k){
    gain[k] = g1[k];
    alpha[k] = a1[k];
  }
  fbNow = fb1;
  if(outGain != 1)
    for(size_t i = 0; i < n; ++i)
      out[i] *= outGain;
}
