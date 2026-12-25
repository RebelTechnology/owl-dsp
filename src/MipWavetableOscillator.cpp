#include "MipWavetableOscillator.h"
#include <float.h>
#include <string.h>

// v if |v| <= MAX_SAMPLE, else (and for NaN and inf) 0: on the bits, as under -ffast-math a float compare can let
// NaN through
static inline float sourceSample(float v){
  return fabs_below(v, nextafterf(MipWavetableOscillator::MAX_SAMPLE, FLT_MAX)) ? v : 0.0f;
}

static uint32_t log2i(size_t n){
  uint32_t b = 0;
  while(((size_t)1 << b) < n)
    ++b;
  return b;
}
static bool isPowerOfTwo(size_t n){
  return n && !(n & (n - 1));
}

/** Little-endian reads from a byte buffer */
static uint32_t rd16(const uint8_t* p){
  return p[0] | (p[1] << 8);
}
static uint32_t rd32(const uint8_t* p){
  return p[0] | (p[1] << 8) | (p[2] << 16) | ((uint32_t)p[3] << 24);
}

void MipWavetableOscillator::fft(float* x, size_t n){
  for(size_t i = 1, j = 0; i < n; ++i){
    size_t bit = n >> 1;
    for(; j & bit; bit >>= 1)
      j ^= bit;
    j ^= bit;
    if(i < j){
      float t = x[2 * i]; x[2 * i] = x[2 * j]; x[2 * j] = t;
      t = x[2 * i + 1]; x[2 * i + 1] = x[2 * j + 1]; x[2 * j + 1] = t;
    }
  }
  for(size_t len = 2; len <= n; len <<= 1){
    size_t half = len >> 1, step = fftLength / len;
    for(size_t i = 0; i < n; i += len){
      for(size_t k = 0; k < half; ++k){
        float wr = twiddle[2 * k * step], wi = twiddle[2 * k * step + 1];
        float* a = x + 2 * (i + k);
        float* b = x + 2 * (i + k + half);
        float tr = b[0] * wr - b[1] * wi;
        float ti = b[0] * wi + b[1] * wr;
        b[0] = a[0] - tr;
        b[1] = a[1] - ti;
        a[0] += tr;
        a[1] += ti;
      }
    }
  }
}

void MipWavetableOscillator::analyse(size_t n){
  const size_t h = n / 2;
  fft(work, h);
  const float scale = 0.5f / n;
  const size_t step = fftLength / n;
  for(size_t k = 1; k < h; ++k){
    const float ar = work[2 * k], ai = work[2 * k + 1];
    const float br = work[2 * (h - k)], bi = -work[2 * (h - k) + 1];
    // even (a + b) / 2 plus W^k times odd (a - b) / 2i
    const float er = ar + br, ei = ai + bi;
    const float or_ = ai - bi, oi = br - ar;
    const float wr = twiddle[2 * k * step], wi = twiddle[2 * k * step + 1];
    spectrum[2 * k] = (er + wr * or_ - wi * oi) * scale;
    spectrum[2 * k + 1] = (ei + wr * oi + wi * or_) * scale;
  }
}

void MipWavetableOscillator::build(size_t index, size_t n){
  building = false;
  analyse(n);
  size_t top = n / 2 - 1;
  float* frame = tables + index * stride;
  for(size_t j = 0; j < levels; ++j){
    size_t len = length[j];
    size_t kmax = std::min(harmonics[j], top);
    const float* g = gains + gainOffset[j];
    memset(work, 0, 2 * len * sizeof(float));
    // table[i] = 2 Re sum_k Y_k e^{+2 pi i k i / L}: Y_k goes in bin L - k
    for(size_t k = 1; k <= kmax; ++k){
      work[2 * (len - k)] = spectrum[2 * k] * g[k - 1];
      work[2 * (len - k) + 1] = spectrum[2 * k + 1] * g[k - 1];
    }
    fft(work, len);
    float* t = frame + offset[j];
    for(size_t i = 0; i < len; ++i)
      t[i] = work[2 * i];
    t[len] = t[0];
  }
}

bool MipWavetableOscillator::nextUnit(size_t& j, size_t& r, size_t points) const {
  if(++r < length[j] / phaseLength(j, points))
    return true;
  r = 0;
  if(j == 0)
    return false;
  --j;
  return true;
}

void MipWavetableOscillator::addPhase(float* z, size_t j, size_t r, size_t p, bool imag) const {
  const size_t len = length[j];
  const size_t kmax = std::min(harmonics[j], buildLength / 2 - 1);
  const float* g = gains + gainOffset[j];
  // e^(2 pi i k r / L) from the twiddles: index k r fftLength / L of fftLength
  const size_t mask = fftLength - 1, half = fftLength / 2;
  const size_t dstep = r * (fftLength / len);
  size_t d = 0;
  for(size_t k = 1; k <= kmax; ++k){
    d = (d + dstep) & mask;
    float wr, wi;
    if(d < half){
      wr = twiddle[2 * d];
      wi = -twiddle[2 * d + 1];
    }else{
      wr = -twiddle[2 * (d - half)];
      wi = twiddle[2 * (d - half) + 1];
    }
    const float h = 0.5f * g[k - 1];
    const float sr = spectrum[2 * k], si = spectrum[2 * k + 1];
    float cr = h * (sr * wr - si * wi);
    float ci = h * (sr * wi + si * wr);
    if(imag){
      float t = cr;
      cr = -ci;
      ci = t;
    }
    // c at bin -k, conj(c) (times 1 or i) at bin k
    size_t bn = (p - (k & (p - 1))) & (p - 1);
    size_t bp = k & (p - 1);
    z[2 * bn] += cr;
    z[2 * bn + 1] += ci;
    if(imag){
      z[2 * bp] -= cr;
      z[2 * bp + 1] += ci;
    }else{
      z[2 * bp] += cr;
      z[2 * bp + 1] -= ci;
    }
  }
}

void MipWavetableOscillator::storePhase(const float* x, size_t j, size_t r, size_t p){
  const size_t len = length[j];
  const size_t m = len / p;
  float* t = tables + buildIndex * stride + offset[j];
  if(m == 1){
    for(size_t i = 0; i < p; ++i)
      t[i] = x[2 * i];
    t[len] = t[0];
    return;
  }
  float* s = work; // staging: work's first fftLength floats
  for(size_t i = 0; i < p; ++i)
    s[i * m + r] = x[2 * i];
  if(r + 1 == m){
    memcpy(t, s, len * sizeof(float));
    t[len] = t[0];
  }
}

template<bool FM>
void MipWavetableOscillator::block(float* out, const float* fm, size_t n){
  if(n == 0)
    return;
  float dinc = (ninc - rinc) / n;
  float dpos = (npos - rpos) / n;
  float span = (float)(frames - 1);
  size_t next = frames > 1 ? stride : 0;
  int32_t di[CHUNK];
  for(size_t done = 0; done < n; done += CHUNK){
    size_t c = std::min(CHUNK, n - done);
    float peak = 0;
    for(size_t k = 0; k < c; ++k){
      float f = rinc + dinc * (done + k + 1);
      if(FM)
        f *= 1 + fm[done + k];
      f = std::clamp(f, -MAX_INC, MAX_INC);
      peak = std::max(peak, fabsf(f));
      di[k] = (int32_t)(f * 4294967296.0f);
    }
    float target = mipFor(peak);
    if(rmip < 0)
      rmip = target;
    float dm = (target - rmip) / c;
    for(size_t k = 0; k < c; ++k){
      float m = rmip + dm * (k + 1);
      size_t j = (size_t)m;
      float y = 0;
      if(j < levels){
        float w = m - j;
        float x = (rpos + dpos * (done + k + 1)) * span;
        size_t fi = (size_t)x;
        if(fi + 1 >= frames)
          fi = frames > 1 ? frames - 2 : 0;
        float ff = frames > 1 ? x - fi : 0;
        const float* f0 = tables + fi * stride;
        y = read(j, f0, next, ff, phase);
        if(w > 0){
          float b = j + 1 < levels ? read(j + 1, f0, next, ff, phase) : 0;
          y += w * (b - y);
        }
      }
      out[done + k] = y;
      phase += (uint32_t)di[k];
    }
    rmip = target;
  }
  rinc = ninc;
  rpos = npos;
}

template void MipWavetableOscillator::block<false>(float* out, const float* fm, size_t n);
template void MipWavetableOscillator::block<true>(float* out, const float* fm, size_t n);

MipWavetableOscillator::MipWavetableOscillator(float sr, size_t maxFrames, size_t maxSource, size_t maxTable)
  : mul(1.0f / sr), maxFrames(std::max(maxFrames, (size_t)1)) {
  sourceLength = std::max((size_t)4, (size_t)1 << log2i(maxSource));
  fftLength = std::max(sourceLength, (size_t)1 << log2i(maxTable));
  levels = std::min((size_t)log2i(sourceLength / 2) + 1, MAX_LEVELS);
  size_t minLength = std::min(MIN_LENGTH, fftLength);
  stride = 0;
  for(size_t j = 0; j < levels; ++j){
    harmonics[j] = (sourceLength / 2) >> j;
    length[j] = std::clamp(OVERSAMPLE * harmonics[j], minLength, fftLength);
    bits[j] = log2i(length[j]);
    offset[j] = stride;
    stride += length[j] + 1;
  }
}

void MipWavetableOscillator::init(){
  tables = new float[maxFrames * stride];
  work = new float[2 * fftLength];
  twiddle = new float[fftLength];
  spectrum = new float[sourceLength];
  gains = new float[sourceLength];
  for(size_t j = 0, n = 0; j < levels; ++j){
    gainOffset[j] = n;
    for(size_t k = 1; k <= harmonics[j] && n < sourceLength; ++k, ++n){
      float s = float(M_PI) * k / length[j];
      float g = s / sinf(s);
      gains[n] = 2 * g * g;
    }
  }
  for(size_t k = 0; k < fftLength / 2; ++k){
    float a = -2 * float(M_PI) * k / fftLength;
    twiddle[2 * k] = cosf(a);
    twiddle[2 * k + 1] = sinf(a);
  }
  // a sine in every frame until something is loaded; build() leaves
  // its own output in work, so each frame gets the sine afresh
  for(size_t f = 0; f < maxFrames; ++f){
    for(size_t i = 0; i < 4; ++i)
      work[i] = i == 1 ? 1 : i == 3 ? -1 : 0;
    build(f, 4);
  }
  frames = 1;
}

MipWavetableOscillator::~MipWavetableOscillator(){
  delete[] tables;
  delete[] work;
  delete[] twiddle;
  delete[] spectrum;
  delete[] gains;
}

bool MipWavetableOscillator::setFrame(size_t index, const float* samples, size_t n){
  if(index >= maxFrames || n < 4 || n > sourceLength || !isPowerOfTwo(n))
    return false;
  for(size_t i = 0; i < n; ++i)
    work[i] = sourceSample(samples[i]);
  build(index, n);
  return true;
}

bool MipWavetableOscillator::beginFrame(size_t index, const float* samples, size_t n, size_t points){
  if(index >= maxFrames || n < 4 || n > sourceLength || !isPowerOfTwo(n) || points < 2)
    return false;
  for(size_t i = 0; i < n; ++i)
    work[i] = sourceSample(samples[i]);
  buildIndex = index;
  buildLength = n;
  buildPoints = std::min((size_t)1 << (log2i(points + 1) - 1), fftLength / 2);
  buildLevel = levels - 1;
  buildPhase = 0;
  analysing = true;
  building = true;
  return true;
}

bool MipWavetableOscillator::buildStep(){
  if(!building)
    return false;
  if(analysing){
    analyse(buildLength);
    analysing = false;
    return true;
  }
  const size_t points = buildPoints;
  size_t j = buildLevel, r = buildPhase;
  const size_t p = phaseLength(j, points);
  // the scratch spectrum past the staging table
  float* z = work + fftLength;
  memset(z, 0, 2 * p * sizeof(float));
  addPhase(z, j, r, p, false);
  size_t j2 = j, r2 = r;
  bool more = nextUnit(j2, r2, points);
  bool pair = more && phaseLength(j2, points) == p;
  if(pair)
    addPhase(z, j2, r2, p, true);
  fft(z, p);
  storePhase(z, j, r, p);
  if(pair){
    storePhase(z + 1, j2, r2, p);
    more = nextUnit(j2, r2, points);
  }
  buildLevel = j2;
  buildPhase = r2;
  building = more;
  return more;
}

size_t MipWavetableOscillator::getBuildSteps(size_t points) const {
  points = std::min((size_t)1 << (log2i(points + 1) - 1), fftLength / 2);
  size_t steps = 1, j = levels - 1, r = 0;
  for(bool more = true; more; ++steps){
    size_t p = phaseLength(j, points);
    more = nextUnit(j, r, points);
    if(more && phaseLength(j, points) == p)
      more = nextUnit(j, r, points);
  }
  return steps;
}

size_t MipWavetableOscillator::load(FloatArray samples, size_t frameLength){
  if(frameLength == 0)
    return 0;
  size_t n = std::min(samples.getSize() / frameLength, maxFrames);
  for(size_t f = 0; f < n; ++f)
    if(!setFrame(f, samples.getData() + f * frameLength, frameLength))
      return 0;
  if(n)
    setFrameCount(n);
  return n;
}

size_t MipWavetableOscillator::loadWav(const void* data, size_t bytes, size_t frameLength, size_t channel){
  const uint8_t* p = (const uint8_t*)data;
  if(!p || bytes < 12 || memcmp(p, "RIFF", 4) || memcmp(p + 8, "WAVE", 4))
    return 0;
  if(frameLength < 4 || frameLength > sourceLength || !isPowerOfTwo(frameLength))
    return 0;
  uint32_t format = 0, channels = 0, bps = 0;
  const uint8_t* body = NULL;
  size_t size = 0;
  for(size_t pos = 12; pos + 8 <= bytes; ){
    size_t len = rd32(p + pos + 4);
    size_t avail = bytes - pos - 8;
    if(!memcmp(p + pos, "fmt ", 4)){
      if(len < 16 || len > avail)
        return 0;
      format = rd16(p + pos + 8);
      channels = rd16(p + pos + 10);
      bps = rd16(p + pos + 22);
      if(format == 0xFFFE && len >= 26)
        format = rd16(p + pos + 32); // WAVE_FORMAT_EXTENSIBLE: the subformat's tag
    }else if(!memcmp(p + pos, "data", 4)){
      body = p + pos + 8;
      size = std::min(len, avail);
      break;
    }
    if(len > avail)
      break;
    pos += 8 + len + (len & 1);
  }
  bool pcm = format == 1 && (bps == 8 || bps == 16 || bps == 24 || bps == 32);
  bool flt = format == 3 && bps == 32;
  if(!body || !channels || (!pcm && !flt))
    return 0;
  size_t width = bps / 8;
  size_t samples = size / (width * channels);
  size_t n = std::min(samples / frameLength, maxFrames);
  size_t ch = channel % channels;
  for(size_t f = 0; f < n; ++f){
    for(size_t i = 0; i < frameLength; ++i){
      const uint8_t* s = body + ((f * frameLength + i) * channels + ch) * width;
      float v;
      if(flt){
        uint32_t u = rd32(s);
        memcpy(&v, &u, 4);
      }else if(bps == 8){
        v = ((int)s[0] - 128) * (1.0f / 128);
      }else if(bps == 16){
        v = (int16_t)rd16(s) * (1.0f / 32768);
      }else if(bps == 24){
        v = (int32_t)((s[0] << 8) | (s[1] << 16) | ((uint32_t)s[2] << 24)) * (1.0f / 2147483648.0f);
      }else{
        v = (int32_t)rd32(s) * (1.0f / 2147483648.0f);
      }
      // a NaN, inf or huge sample would leave the frame NaN
      work[i] = sourceSample(v);
    }
    build(f, frameLength);
  }
  if(n)
    setFrameCount(n);
  return n;
}

MipWavetableOscillator* MipWavetableOscillator::create(float sr, size_t maxFrames, size_t maxSource, size_t maxTable){
  MipWavetableOscillator* osc = new MipWavetableOscillator(sr, maxFrames, maxSource, maxTable);
  osc->init();
  return osc;
}

MipWavetableOscillator* MipWavetableOscillator::create(FloatArray cycles, size_t frameLength, float sr, size_t maxTable){
  size_t n = frameLength ? std::max(cycles.getSize() / frameLength, (size_t)1) : 1;
  MipWavetableOscillator* osc = create(sr, n, frameLength, maxTable);
  osc->load(cycles, frameLength);
  return osc;
}
