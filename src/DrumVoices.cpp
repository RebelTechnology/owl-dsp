#include "DrumVoices.h"
#include <string.h>

void DrumResonator::setFrequency(float f, float sr){
  float half = (float)M_PI * std::clamp(f, 0.0f, 0.45f * sr) / sr;
  e = 2 * sinf(half);
  c = cosf(half);
}

void DrumBiquad::setBandpass(float fc, float q, float sr){
  float c, alpha;
  prototype(fc, q, sr, c, alpha);
  g = alpha / (1 + alpha);
  poles(c, alpha);
}

void DrumBiquad::setHighpass(float fc, float q, float sr){
  float c, alpha;
  prototype(fc, q, sr, c, alpha);
  g = 0.5f * (1 + c) / (1 + alpha);
  poles(c, alpha);
}

void DrumBiquad::prototype(float fc, float q, float sr, float& c, float& alpha){
  float w = 2 * (float)M_PI * std::clamp(fc, 1.0f, 0.49f * sr) / sr;
  c = cosf(w);
  alpha = sinf(w) * 0.5f / std::clamp(q, 0.05f, 1e6f);
}

void DrumBiquad::poles(float c, float alpha){
  float n = 1 / (1 + alpha);
  a1 = -2 * c * n;
  a2 = (1 - alpha) * n;
}

void DrumOnePole::set(float fc, float sr){
  fc = std::clamp(fc, 0.0f, 0.49f * sr);
  a = fc >= 0.49f * sr ? 1.0f : 1 - expf(-2 * (float)M_PI * fc / sr);
}

void DrumMath::drive(float* x, size_t n, float drive, float norm){
  if(drive <= 0)
    return;
  const float g = 1 + 4 * drive;
  for(size_t i = 0; i < n; ++i)
    x[i] = softclip(g * x[i]) * norm;
}

float DrumMath::driveNorm(float drive){
  return drive > 0 ? 1 / softclip(1 + 4 * drive) : 1.0f;
}

BassDrum808::BassDrum808(float sr): sr(sr), pulseLength(std::max((int)(0.001f * sr + 0.5f), 1)) {
  setFrequency(frequency);
  res.e = e0;
  setDecay(decay);
  setTone(toneFrequency);
}

void BassDrum808::setFrequency(float f){
  frequency = f;
  DrumResonator base;
  base.setFrequency(f, sr);
  e0 = base.e;
  res.c = base.c;
}

void BassDrum808::trigger(float velocity){
  if(!DrumGuard::velocity(velocity))
    return;
  strike += velocity;
  pulse = click * velocity;
  pulseLeft = pulseLength;
}

void BassDrum808::reset(){
  res.clear();
  tone.clear();
  pulseLeft = 0;
  strike = 0;
}

BassDrum808* BassDrum808::create(float sr){
  return new BassDrum808(sr);
}

void BassDrum808::destroy(BassDrum808* obj){
  delete obj;
}

BassDrum909::BassDrum909(float sr, uint32_t seed): sr(sr), noise(seed) {
  setSweep(sweep);
  setDecay(decay);
  setClickTime(clickTime);
  setTone(toneFrequency);
}

void BassDrum909::process(float* out, size_t len){
  if(pending > 0){
    phase = 0;
    amp.trigger(pending);
    clickEnv.trigger(pending * click);
    sweepEnv.trigger(1);
    pending = 0;
  }
  const float is = 1 / sr;
  // the state in locals, which out[] can't alias
  DrumDecay a = amp, ce = clickEnv, se = sweepEnv;
  DrumOnePole t = tone;
  DrumNoise nz = noise;
  float ph = phase;
  for(size_t i = 0; i < len; ++i){
    float f = end + (start - end) * se.next();
    float s = DrumMath::sine(ph) * a.next();
    ph += f * is;
    if(ph >= 1)
      ph -= 1;
    float c = t.tick(nz.next() * ce.next());
    out[i] = s + c;
  }
  amp = a; clickEnv = ce; sweepEnv = se;
  tone = t;
  noise = nz;
  phase = ph;
  DrumMath::drive(out, len, drive, norm);
  amp.settle();
  clickEnv.settle();
  sweepEnv.settle();
}

void BassDrum909::reset(){
  amp.clear();
  clickEnv.clear();
  sweepEnv.clear();
  tone.clear();
  phase = 0;
  pending = 0;
}

BassDrum909* BassDrum909::create(float sr){
  return new BassDrum909(sr);
}

void BassDrum909::destroy(BassDrum909* obj){
  delete obj;
}

void SnareDrum::design(){
  m1.setFrequency(frequency, sr);
  m2.setFrequency(frequency * ratio, sr);
  m1.setDecay(toneDecay, sr);
  m2.setDecay(toneDecay, sr);
}

void SnareDrum::designFilter(){
  if(highpass)
    filter.setHighpass(noiseFrequency, noiseQ, sr);
  else
    filter.setBandpass(noiseFrequency, noiseQ, sr);
}

SnareDrum::SnareDrum(float sr, uint32_t seed): sr(sr), noise(seed) {
  design();
  designFilter();
  noiseEnv.setDecay(noiseDecay, sr);
}

void SnareDrum::setNoiseFilter(float fc, float q){
  noiseFrequency = fc;
  noiseQ = q;
  designFilter();
}

void SnareDrum::reset(){
  m1.clear();
  m2.clear();
  filter.clear();
  noiseEnv.clear();
  pending = 0;
}

SnareDrum* SnareDrum::create(float sr){
  return new SnareDrum(sr);
}

void SnareDrum::destroy(SnareDrum* obj){
  delete obj;
}

void HiHat::design(){
  static const float f808[OSCILLATORS] = {205.3f, 304.4f, 369.6f, 522.7f, 540.0f, 800.0f};
  for(int k = 0; k < OSCILLATORS; ++k){
    // a floor for tune 0, where the squares stand still
    // NaN (a NaN tune) as inf: the edges' loop runs on it
    float i = f808[k] * tune / sr;
    i = is_finite(i) ? std::clamp(i, 1e-7f, 0.45f) : 0.45f;
    next[k] *= inc[k] / i; // the same phase to go to the edge
    inc[k] = i;
    half[k] = 0.5f / i;
  }
}

template<bool render>
void HiHat::edges(size_t n){
  if(render){
    memset(steps, 0, n * sizeof(float));
    memset(residual, 0, n * sizeof(float));
    steps[0] = carryStep;
    residual[0] = carryAfter;
  }
  level += carryStep;
  carryStep = carryAfter = 0;
  const float end = (float)n;
  for(int k = 0; k < OSCILLATORS; ++k){
    float t = next[k], s = step[k];
    for(float a = ceilf(t); a <= end; a = ceilf(t)){
      const float u = a - t, v = 1 - u;
      const size_t at = (size_t)a; // >= 1: an edge is never before the chunk
      if(render)
        residual[at - 1] += 0.5f * s * u * u;
      if(at < n){
        level += s;
        if(render){
          steps[at] += s;
          residual[at] -= 0.5f * s * v * v;
        }
      }else{
        carryStep += s;
        carryAfter -= 0.5f * s * v * v;
      }
      t += half[k];
      s = -s;
    }
    next[k] = t - end;
    step[k] = s;
  }
}

HiHat::HiHat(float sr, uint32_t seed): sr(sr), noiseGen(seed) {
  for(int k = 0; k < OSCILLATORS; ++k){
    inc[k] = 0;
    next[k] = 0;
  }
  design();
  for(int k = 0; k < OSCILLATORS; ++k){
    // phases spread, so the edges don't coincide at the start
    float p = 0.137f * k;
    bool up = p < 0.5f;
    level += up ? 1.0f : -1.0f;
    step[k] = up ? -2.0f : 2.0f;
    next[k] = ((up ? 0.5f : 1.0f) - p) / inc[k];
  }
  low.setBandpass(lowFrequency, lowQ, sr);
  high.setBandpass(highFrequency, highQ, sr);
  hp.setHighpass(hpFrequency, 0.7071068f, sr);
}

void HiHat::trigger(float velocity, bool open){
  if(!DrumGuard::velocity(velocity))
    return;
  pending = velocity;
  pendingOpen = open;
  pendingChoke = false;
}

void HiHat::process(float* out, size_t len){
  if(pendingChoke){
    lowEnv.setDecay(0.005f, sr);
    highEnv.setDecay(0.005f, sr);
    pendingChoke = false;
  }
  if(pending > 0){
    lowEnv.setDecay(lowDecay, sr);
    highEnv.setDecay(pendingOpen ? openDecay : closedDecay, sr);
    lowEnv.trigger(pending * lowLevel);
    highEnv.trigger(pending * highLevel);
    pending = 0;
  }
  const bool lowOn = lowEnv.getLevel() != 0, highOn = highEnv.getLevel() != 0;
  if(!lowOn && !highOn){
    // silent: the oscillators run on, nothing else
    for(size_t pos = 0; pos < len; pos += CHUNK)
      edges<false>(std::min(CHUNK, len - pos));
    memset(out, 0, len * sizeof(float));
    return;
  }
  for(size_t pos = 0; pos < len; pos += CHUNK){
    const size_t n = std::min(CHUNK, len - pos);
    float sum = level;
    edges<true>(n);
    float* o = out + pos;
    for(size_t i = 0; i < n; ++i){
      sum += steps[i];
      o[i] = (sum + residual[i]) * (1.0f / OSCILLATORS);
    }
    if(noise != 0){
      DrumNoise nz = noiseGen;
      for(size_t i = 0; i < n; ++i)
        o[i] += noise * nz.next();
      noiseGen = nz;
    }
    // the state in locals, which o[] can't alias
    DrumBiquad lo = low, hi = high, h = hp;
    DrumDecay le = lowEnv, he = highEnv;
    if(lowOn && highOn){
      for(size_t i = 0; i < n; ++i){
        float metal = o[i];
        float y = lo.bandpass(metal) * le.next() + hi.bandpass(metal) * he.next();
        o[i] = h.highpass(y);
      }
    }else if(highOn){
      for(size_t i = 0; i < n; ++i)
        o[i] = h.highpass(hi.bandpass(o[i]) * he.next());
    }else{
      for(size_t i = 0; i < n; ++i)
        o[i] = h.highpass(lo.bandpass(o[i]) * le.next());
    }
    low = lo; high = hi; hp = h;
    lowEnv = le; highEnv = he;
  }
  lowEnv.settle();
  highEnv.settle();
  // a branch that has fallen silent restarts from rest; so does the
  // high-pass once both have (its state is below -180 dB by then)
  if(lowOn && lowEnv.getLevel() == 0)
    low.clear();
  if(highOn && highEnv.getLevel() == 0)
    high.clear();
  if(lowEnv.getLevel() == 0 && highEnv.getLevel() == 0)
    hp.clear();
}

void HiHat::reset(){
  low.clear();
  high.clear();
  hp.clear();
  lowEnv.clear();
  highEnv.clear();
  pending = 0;
  pendingChoke = false;
}

HiHat* HiHat::create(float sr){
  return new HiHat(sr);
}

void HiHat::destroy(HiHat* obj){
  delete obj;
}

Clap::Clap(float sr, uint32_t seed): sr(sr), noise(seed) {
  setSpacing(spacing);
  setBurstDecay(burstDecay);
  setTailDecay(tailDecay);
  setFilter(1000, 1.5f);
}

void Clap::process(float* out, size_t len){
  if(pending > 0){
    velocity = pending;
    left = bursts;
    wait = 0;
    pending = 0;
  }
  DrumDecay be = burstEnv, te = tailEnv;
  DrumBiquad fl = filter;
  DrumNoise nz = noise;
  int l = left, w = wait;
  for(size_t i = 0; i < len; ++i){
    if(l > 0 && w-- == 0){
      be.trigger(velocity);
      if(--l == 0)
        te.trigger(velocity * tailLevel);
      else
        w = spacingSamples - 1;
    }
    float env = be.next() + te.next();
    out[i] = fl.bandpass(nz.next()) * env;
  }
  burstEnv = be; tailEnv = te;
  filter = fl;
  noise = nz;
  left = l; wait = w;
  burstEnv.settle();
  tailEnv.settle();
}

void Clap::reset(){
  filter.clear();
  burstEnv.clear();
  tailEnv.clear();
  left = 0;
  pending = 0;
}

Clap* Clap::create(float sr){
  return new Clap(sr);
}

void Clap::destroy(Clap* obj){
  delete obj;
}

const float* Tom::ratios(){
  static const float r[MAX_MODES] = {1.0f, 1.5933f, 2.1355f, 2.2954f, 2.6531f, 2.9173f,
                                     3.1555f, 3.5001f, 3.5985f, 3.6475f, 4.0589f, 4.1317f};
  return r;
}

void Tom::design(){
  const float* ratio = ratios();
  float g = 1 / sqrtf((float)modes), w = 1;
  for(size_t k = 0; k < modes; ++k){
    float half = (float)M_PI * std::clamp(frequency * ratio[k], 0.0f, 0.49f * sr) / sr;
    float t60 = decay / powf(ratio[k], damping);
    target[k].e1 = 2 * sinf(half);
    target[k].r = DrumDecay::factor(t60, sr);
    target[k].g = w * g * cosf(half);
    w *= brightness;
  }
  changed = false;
}

Tom::Mode Tom::goal(size_t k) const {
  const Target& t = target[k];
  float e = std::min(t.e1 * applied, 1.99f); // the magic circle is stable for e < 2
  return Mode{0, 0, t.r, t.r * e, t.r * (1 - e * e), t.g};
}

void Tom::snap(){
  for(size_t k = 0; k < modes; ++k){
    Mode m = goal(k);
    mode[k].r = m.r;
    mode[k].b = m.b;
    mode[k].c = m.c;
    mode[k].g = m.g;
  }
}

template<int ramp>
void Tom::pair(Mode& p, Mode& q, const float* d, float u, float* out, size_t n){
  float xp = p.x, yp = p.y, rp = p.r, bp = p.b, cp = p.c, gp = p.g;
  float xq = q.x, yq = q.y, rq = q.r, bq = q.b, cq = q.c, gq = q.g;
  if(u != 0){
    const float r0 = ramp >= 2 ? rp + d[0] : rp, r1 = ramp >= 2 ? rq + d[4] : rq;
    if(r0 > 1e-20f)
      xp += u / r0;
    if(r1 > 1e-20f)
      xq += u / r1;
  }
  for(size_t i = 0; i < n; ++i){
    if(ramp >= 1){ bp += d[1]; cp += d[2]; bq += d[5]; cq += d[6]; }
    if(ramp >= 2){ rp += d[0]; gp += d[3]; rq += d[4]; gq += d[7]; }
    float x0 = xp, x1 = xq;
    xp = rp * x0 - bp * yp;
    xq = rq * x1 - bq * yq;
    yp = bp * x0 + cp * yp;
    yq = bq * x1 + cq * yq;
    out[i] += gp * yp + gq * yq;
  }
  p.x = xp; p.y = yp;
  q.x = xq; q.y = yq;
  if(ramp >= 1){ p.b = bp; p.c = cp; q.b = bq; q.c = cq; }
  if(ramp >= 2){ p.r = rp; p.g = gp; q.r = rq; q.g = gq; }
}

void Tom::render(float u, bool full, bool bent, float* out, size_t n){
  memset(out, 0, n * sizeof(float));
  const float k = 1.0f / n;
  for(size_t j = 0; j < modes; j += 2){
    Mode& p = mode[j];
    Mode& q = mode[j + 1]; // the silent one past an odd count
    if(full || bent){
      Mode gp = goal(j), gq = j + 1 < modes ? goal(j + 1) : q;
      const float d[8] = {(gp.r - p.r) * k, (gp.b - p.b) * k, (gp.c - p.c) * k, (gp.g - p.g) * k,
                          (gq.r - q.r) * k, (gq.b - q.b) * k, (gq.c - q.c) * k, (gq.g - q.g) * k};
      if(full)
        pair<2>(p, q, d, u, out, n);
      else
        pair<1>(p, q, d, u, out, n);
    }else{
      pair<0>(p, q, nullptr, u, out, n);
    }
  }
  // land exactly on the targets
  if(full || bent)
    snap();
  silent = true;
  for(size_t j = 0; j < modes; ++j){
    Mode& m = mode[j];
    if(m.x * m.x + m.y * m.y < 1e-18f)
      m.x = m.y = 0;
    else
      silent = false;
  }
}

Tom::Tom(float sr, size_t maxBlock, size_t modes): sr(sr), maxBlock(std::max(maxBlock, (size_t)1)), modes(std::clamp(modes, (size_t)1, MAX_MODES)) {
  memset(mode, 0, sizeof(mode));
  memset(target, 0, sizeof(target));
  setSweep(sweep);
  design();
  snap();
}

void Tom::setSweep(float tau){
  sweep = tau;
  bendFactor = tau > 0 ? expf(-1 / (tau * sr)) : 0.0f;
  bendLength = 0;
}

void Tom::process(float* out, size_t len){
  for(size_t pos = 0; pos < len; pos += maxBlock){
    size_t n = std::min(maxBlock, len - pos);
    float u = 0;
    if(pending > 0){
      u = pending;
      bendEnv.trigger(bend * pending);
      pending = 0;
    }
    // the multiplier at the block's end, which the modes ramp to: the
    // bend's factor for n samples, kept for the next block of n
    if(n != bendLength){
      bendLength = n;
      bendEnv.setFactor(powf(bendFactor, (float)n));
    }
    bendEnv.next();
    bendEnv.settle(1e-5f);
    float m = 1 + bendEnv.getLevel();
    const bool full = changed, bent = m != applied;
    if(full)
      design();
    applied = m;
    if(silent && u == 0){
      // nothing rings: the coefficients go straight to their targets
      if(full || bent)
        snap();
      memset(out + pos, 0, n * sizeof(float));
      continue;
    }
    render(u, full, bent, out + pos, n);
  }
}

void Tom::reset(){
  bendEnv.clear();
  applied = 1;
  design();
  snap();
  for(size_t k = 0; k < modes; ++k)
    mode[k].x = mode[k].y = 0;
  silent = true;
  pending = 0;
}

Tom* Tom::create(float sr, size_t modes, size_t maxBlock){
  return new Tom(sr, maxBlock, std::clamp(modes, (size_t)1, MAX_MODES));
}

void Tom::destroy(Tom* obj){
  delete obj;
}

TunedDrum::TunedDrum(float sr): sr(sr) {
  setPunchTime(punchTime);
  amp.setDecay(decay, sr);
}

void TunedDrum::setDecay(float t60){
  decay = t60;
  if(!pendingOff)
    amp.setDecay(t60, sr);
}

void TunedDrum::noteOn(float hz, float velocity){
  if(!DrumGuard::velocity(velocity))
    return;
  pendingOn = true;
  pendingOff = false;
  pendingFrequency = std::clamp(hz, 1.0f, 1e6f);
  pendingVelocity = velocity;
}

void TunedDrum::process(float* out, size_t len){
  if(pendingOn){
    bool sounding = amp.getLevel() > 1e-4f;
    target = std::min(pendingFrequency, 0.45f * sr);
    if(glide > 0 && sounding){
      glideLength = glideLeft = DrumGuard::samples(glide * sr);
      glideFrom = frequency;
      glideFactor = powf(target / frequency, 1.0f / glideLeft);
    }else{
      glideLeft = 0;
      frequency = target;
    }
    if(!(legato && sounding && glide > 0)){
      phase = 0;
      amp.trigger(pendingVelocity);
      punchEnv.trigger(std::max(pendingVelocity * punch, 0.0f));
    }
    amp.setDecay(decay, sr);
    pendingOn = false;
  }
  if(pendingOff){
    amp.setDecay(release, sr);
    pendingOff = false;
  }
  if(glideLeft > 0) // exact at each block's start: no rounding carried over
    frequency = glideFrom * powf(target / glideFrom, (float)(glideLength - glideLeft) / glideLength);
  const float is = 1 / sr;
  DrumDecay a = amp, pe = punchEnv;
  float ph = phase, fr = frequency;
  int gl = glideLeft;
  for(size_t i = 0; i < len; ++i){
    if(gl > 0){
      fr = --gl ? fr * glideFactor : target;
    }
    float f = std::min(fr * (1 + pe.next()), 0.9f * sr); // the phase wraps at most once a sample
    float s = DrumMath::sine(ph) * a.next();
    ph += f * is;
    if(ph >= 1)
      ph -= 1;
    out[i] = s;
  }
  amp = a; punchEnv = pe;
  phase = ph; frequency = fr;
  glideLeft = gl;
  DrumMath::drive(out, len, drive, norm);
  amp.settle();
  punchEnv.settle();
}

void TunedDrum::reset(){
  amp.clear();
  punchEnv.clear();
  glideLeft = 0;
  frequency = target;
  phase = 0;
  pendingOn = pendingOff = false;
}

TunedDrum* TunedDrum::create(float sr){
  return new TunedDrum(sr);
}

void TunedDrum::destroy(TunedDrum* obj){
  delete obj;
}

void Ratchet::start(int hits, float velocityFrom, float velocityTo){
  count = left = std::max(hits, 0);
  from = velocityFrom;
  to = velocityTo;
  wait = 0;
}

Ratchet* Ratchet::create(float sr){
  return new Ratchet(sr);
}

void Ratchet::destroy(Ratchet* obj){
  delete obj;
}
