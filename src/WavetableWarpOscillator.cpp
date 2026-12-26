#include "WavetableWarpOscillator.h"

void WavetableWarpOscillator::correct(float d, float h, float c){
  h *= 1.0f / 213;
  c *= 1.0f / 4260;
  float d2 = d * d;
  acc[0] += h * (d2 * d * (11 * d - 1)) + c * (d2 * d2 * (44 * d - 5));
  acc[1] += h * (10 + d * (41 + d * (63 + d * (6 - 13.5f * d))))
    + c * (39 + d * (200 + d * (410 + d * (420 + d * (30 - 54 * d)))));
  acc[2] += h * (-106.5f + d * (131 + d2 * (-48 + 13.5f * d)))
    + c * (1045 + d * (-2130 + d * (1310 + d2 * (-240 + 54 * d))));
  acc[3] += h * (-10 + d * (41 + d * (-63 + d * (43 - 11 * d))))
    + c * (39 + d * (-200 + d * (410 + d * (-420 + d * (215 - 44 * d)))));
}

float WavetableWarpOscillator::limitFor(float peak) const {
  if(peak <= 0)
    return mode == BEND ? 1.0f : mode == SYNC ? SYNC_MAX : FORMANT_MAX;
  float t = std::max(peak, fadeInc);
  if(mode == BEND){
    // the largest B = BEND_MAX |amount| with peak (1 + B) / (1 - 2 e(B)
    // peak) <= t, for e(B) = bendLines(B)
    float b = t * (1 - 2 * BEND_LINES * peak) / peak - 1;
    if(b < BEND_SMALL)
      b = std::min((t - peak) / (peak * (1 + 2 * BEND_LINES / BEND_SMALL * t)), BEND_SMALL);
    return b * (1 / BEND_MAX);
  }
  if(mode == FORMANT)
    return std::max(t * (1 - 2 * peak) / peak - 1, 1.0f);
  return std::max(t / peak, 1.0f);
}

float WavetableWarpOscillator::logFor(float peak, float r) const {
  float den = 1 - 2 * std::min((r - 1) * (1 / WINDOW_EDGE), 1.0f) * peak;
  if(den <= 0)
    return logMax;
  if(peak <= 0)
    return -64;
  return log2f(twoK0 * peak / den);
}

float WavetableWarpOscillator::mipOfLog(float u) const {
  if(u >= logMax)
    return (float)levels;
  float fl = floorf(u);
  float x = (u - fl - (1 - MipWavetableOscillator::MIP_FADE)) * (1 / MipWavetableOscillator::MIP_FADE);
  return std::clamp(fl + 1 + std::clamp(x, 0.0f, 1.0f), 0.0f, (float)levels);
}

float WavetableWarpOscillator::mipFor(float peak, float w) const {
  float s = 1, e = 0;
  if(mode == BEND){
    s = 1 + BEND_MAX * w;
    e = bendLines(BEND_MAX * w);
  }else if(mode == SYNC){
    s = w;
  }
  float den = 1 - 2 * e * peak;
  float inc = den > 0 ? peak * s / den : MAX_INC;
  if(inc >= MAX_INC)
    return (float)levels;
  float m = bank->getMip(inc / mul);
  if(mode == SPECTRAL && w > 0 && m < levels - 1)
    m = std::min(m + w * (levels - 1), (float)(levels - 1));
  return m;
}

template<WavetableWarpOscillator::Mode M, bool FM>
void WavetableWarpOscillator::block(float* out, const float* fm, size_t n){
  if(n == 0)
    return;
  float dinc = (ninc - rinc) / n;
  float dpos = (npos - rpos) / n;
  float damt = (namt - ramt) / n;
  size_t frames = bank->getFrameCount();
  float span = (float)(frames - 1);
  Tap tap;
  tap.next = frames > 1 ? frameStride : 0;
  // FORMANT's and SYNC's ratio, rmax^a, steps geometrically along the
  // amount's ramp, unless the ramp crosses the clamp at 0
  constexpr bool RATIO = M == FORMANT || M == SYNC;
  const float rmax = M == FORMANT ? FORMANT_MAX : SYNC_MAX;
  const bool geometric = RATIO && std::min(ramt, namt) >= 0;
  const float q = geometric ? powf(rmax, damt) : 1;
  float r = RATIO ? ratio(rmax, ramt) : 1;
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
      di[k] = (int32_t)(f * PHASE);
    }
    float a0 = ramt + damt * (done + 1), a1 = ramt + damt * (done + c);
    float lim = limitFor(peak);
    float w;
    if(M == BEND)
      w = std::min(std::max(fabsf(a0), fabsf(a1)), lim);
    else if(RATIO)
      w = std::min(ratio(rmax, std::max(a0, a1)), lim);
    else
      w = std::max(a0, a1);
    float target, dm = 0;
    if constexpr(M == FORMANT){
      target = logFor(peak, w);
      if(rmip < 0 || !logValid)
        rlog = target;
    }else{
      target = mipFor(peak, w);
      if(rmip < 0)
        rmip = target;
      dm = (target - rmip) / c;
    }
    // FORMANT: the levels of ratios fn and fn + 1, each ramped over the
    // chunk from the last chunk's to this one's
    uint32_t fn = 0;
    float m0 = 0, dm0 = 0, m1 = 0, dm1 = 0;
    for(size_t k = 0; k < c; ++k){
      size_t s = done + k + 1;
      float a = ramt + damt * s;
      if(RATIO)
        r = geometric ? r * q : ratio(rmax, a);
      float rl = std::min(r, lim);
      if constexpr(M != FORMANT){
        float m = rmip + dm * (k + 1);
        tap.j = (size_t)m;
        tap.w = m - tap.j;
      }
      float x = (rpos + dpos * s) * span;
      size_t fi = (size_t)x;
      if(fi + 1 >= frames)
        fi = frames > 1 ? frames - 2 : 0;
      tap.ff = frames > 1 ? x - fi : 0;
      tap.fo = fi * frameStride;
      float y;
      if constexpr(M == BEND){
        float amp = BEND_MAX * std::clamp(a, -lim, lim) * float(PHASE / (2 * M_PI));
        float warp = amp * (sin32(phase - centre) + sin32(centre));
        y = tone(tap, phase + (uint32_t)(int32_t)warp);
      }else if constexpr(M == FORMANT){
        // an index into LOG2N: at most FORMANT_MAX, for any rl (NaN too: fabs_below() tests the bits)
        uint32_t i = fabs_below(rl, FORMANT_MAX) ? (uint32_t)rl : (uint32_t)FORMANT_MAX;
        float fr = rl - i;
        fr *= fr * (3 - 2 * fr);
        if(i != fn){
          fn = i;
          m0 = mipOfLog(rlog + LOG2N[i]);
          dm0 = (mipOfLog(target + LOG2N[i]) - m0) / c;
          m1 = mipOfLog(rlog + LOG2N[i + 1]);
          dm1 = (mipOfLog(target + LOG2N[i + 1]) - m1) / c;
        }
        float m = m0 + dm0 * (k + 1);
        tap.j = (size_t)m;
        tap.w = m - tap.j;
        y = tone(tap, phase * i);
        if(fr > 0){
          m = m1 + dm1 * (k + 1);
          tap.j = (size_t)m;
          tap.w = m - tap.j;
          y += fr * (tone(tap, phase * (i + 1)) - y);
        }
        float depth = std::min(rl - 1, 1.0f);
        y *= 1 - depth * 0.5f * (1 - sin32(phase + 0x40000000u));
      }else if constexpr(M == SYNC){
        uint32_t rq = (uint32_t)(rl * 65536);
        y = tone(tap, (uint32_t)(((uint64_t)phase * rq) >> 16));
      }else{
        y = tone(tap, phase);
      }
      acc[2] += y;
      out[done + k] = acc[0];
      acc[0] = acc[1];
      acc[1] = acc[2];
      acc[2] = acc[3];
      acc[3] = 0;
      uint32_t prev = phase;
      phase += (uint32_t)di[k];
      if constexpr(M == SYNC){
        bool fwd = di[k] > 0;
        if(di[k] != 0 && (fwd ? phase < prev : phase > prev)){
          // the restart, d samples before the next sample
          float inc = fabsf((float)di[k]);
          float d = std::clamp((fwd ? (float)phase : PHASE - (float)phase) / inc, 0.0f, 1.0f);
          uint32_t end = (uint32_t)(rl * 65536) << 16; // the slave at the end of a cycle
          float v0 = tone(tap, 0), v1 = tone(tap, end);
          float s0 = toneSlope(tap, 0), s1 = toneSlope(tap, end);
          float sdt = rl * di[k] * UNIT;
          if(fwd)
            correct(d, v0 - v1, (s0 - s1) * sdt);
          else
            correct(d, v1 - v0, (s1 - s0) * sdt);
        }
      }
    }
    if constexpr(M == FORMANT){
      // another mode taking over ramps from the ratio-1 level
      rlog = target;
      rmip = mipOfLog(target);
    }else{
      rmip = target;
    }
  }
  logValid = M == FORMANT;
  rinc = ninc;
  rpos = npos;
  ramt = namt;
}

template<bool FM>
void WavetableWarpOscillator::render(float* out, const float* fm, size_t n){
  switch(mode){
  case BEND:
    block<BEND, FM>(out, fm, n);
    break;
  case FORMANT:
    block<FORMANT, FM>(out, fm, n);
    break;
  case SPECTRAL:
    block<SPECTRAL, FM>(out, fm, n);
    break;
  default:
    block<SYNC, FM>(out, fm, n);
    break;
  }
}

template void WavetableWarpOscillator::render<false>(float* out, const float* fm, size_t n);
template void WavetableWarpOscillator::render<true>(float* out, const float* fm, size_t n);

WavetableWarpOscillator::WavetableWarpOscillator(MipWavetableOscillator* bank) : bank(bank) {
  mul = 1.0f / bank->getSampleRate();
  levels = bank->getLevels();
  fadeInc = exp2f(-1 - MipWavetableOscillator::MIP_FADE);
  twoK0 = 2.0f * bank->getHarmonics(0);
  logMax = log2f(twoK0 * MAX_INC);
  for(size_t j = 0; j < levels; ++j){
    FloatArray t = bank->getTable(0, j);
    base[j] = t.getData();
    bits[j] = 0;
    while(((size_t)1 << bits[j]) < t.getSize())
      ++bits[j];
  }
  frameStride = bank->getMaxFrames() > 1 ? bank->getTable(1, 0).getData() - base[0] : 0;
  for(size_t i = 0; i <= SINE_SIZE; ++i)
    sine[i] = sinf(2 * float(M_PI) * i / SINE_SIZE);
}
