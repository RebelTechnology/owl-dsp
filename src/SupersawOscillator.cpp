#include "SupersawOscillator.h"

SupersawOscillator::SupersawOscillator(float sr, BlepOscillator** osc, Drift** drift, float* buffer, size_t bufferSize, uint32_t seed)
  : osc(osc), drift(drift), buffer(buffer), bufferSize(bufferSize), rng(seed), sr(sr) {
  for(int k = 0; k < MAX_VOICES; ++k){
    osc[k]->setWaveform(BlepOscillator::SAW);
    gain[k] = 0;
  }
  for(int k = 0; k < VIRUS_SAWS; ++k)
    drift[k]->setSeed(driftSeed(seed, k));
  targets(gain);
  randomisePhases(0, VOICES);
}

void SupersawOscillator::randomisePhases(int from, int to){
  for(int k = from; k < to; ++k)
    osc[k]->setPhase(rng.nextFloat() * float(2 * M_PI));
}

uint32_t SupersawOscillator::driftSeed(uint32_t seed, int k){
  // the JP voices keep their seeds; the two extra saws' stay clear of
  // the next seed's
  return k < VOICES ? seed * VOICES + k : 0x80000000u ^ (seed * 2 + (k - VOICES));
}

void SupersawOscillator::targets(float* t) const {
  if(mode == JP){
    for(int k = 0; k < VOICES; ++k)
      t[k] = getVoiceGain(k) * LEVEL;
    return;
  }
  float power = 0;
  for(int k = 0; k < VIRUS_SAWS; ++k){
    t[k] = getVoiceGain(k);
    power += t[k] * t[k];
  }
  const float norm = VIRUS_LEVEL / sqrtf(power * (1 + subLevel * subLevel));
  for(int k = 0; k < VIRUS_SAWS; ++k){
    t[k] *= norm;
    t[VIRUS_SAWS + k] = subLevel * t[k];
  }
}

void SupersawOscillator::filter(float* out, size_t n, float fc){
  // |fc|: through-zero FM can take the frequency below 0, where g < 0 is unstable
  const float g = tanf(float(M_PI) * std::min(std::max(fabsf(fc) / sr, 1e-5f), 0.49f));
  const float k = 1.414213562f;
  const float a = 1.0f / (1.0f + g * (g + k));
  for(size_t i = 0; i < n; ++i){
    float hp = (out[i] - (g + k) * s1 - s2) * a;
    float v1 = g * hp;
    float bp = v1 + s1;
    s1 = bp + v1;
    float v2 = g * bp;
    s2 += 2 * v2;
    out[i] = hp;
  }
}

void SupersawOscillator::voice(float* out, size_t n, int k, float f, float* g0, const float* inc){
  const float g = g0[k], d = inc[k];
  if(g == 0){
    if(d == 0)
      return;
    // back from silence: one sample's step to f, which BlepOscillator takes
    // unramped, so the fade-in does not glide from the voice's last
    // frequency
    osc[k]->setFrequency(f);
    osc[k]->generate(0.0f);
  }
  osc[k]->setFrequency(f);
  const int len = n;
  if(!osc[k]->mix(out, n, g, d)){
    FloatArray tmp(buffer, n);
    osc[k]->generate(tmp);
    // the ramp's value computed at each sample, not accumulated, so the
    // loop carries no dependency
    for(int i = 0; i < len; ++i)
      out[i] += (g + d * (i + 1)) * buffer[i];
  }
  g0[k] = g + d * len;
}

void SupersawOscillator::chunk(float* out, size_t n, float* g0, const float* inc){
  const int saws = mode == JP ? VOICES : VIRUS_SAWS;
  float ratio[VIRUS_SAWS];
  for(size_t i = 0; i < n; ++i)
    out[i] = 0;
  for(int k = 0; k < saws; ++k){
    ratio[k] = getVoiceRatio(k);
    if(driftCents > 0){
      ratio[k] *= drift[k]->getPitchRatio();
      drift[k]->advance(n);
    }
    voice(out, n, k, freq * ratio[k], g0, inc);
  }
  if(mode == VIRUS)
    for(int k = 0; k < VIRUS_SAWS; ++k)
      voice(out, n, VIRUS_SAWS + k, 0.5f * freq * ratio[k], g0, inc);
}

float SupersawOscillator::detuneCurve(float x){
  x = std::clamp(x, 0.0f, 1.0f);
  int i = 1;
  while(i < CURVE_POINTS - 1 && x > CURVE_X[i])
    ++i;
  float t = (x - CURVE_X[i - 1]) / (CURVE_X[i] - CURVE_X[i - 1]);
  return CURVE_D[i - 1] + t * (CURVE_D[i] - CURVE_D[i - 1]);
}

void SupersawOscillator::setMode(Mode m){
  if(m == mode)
    return;
  mode = m;
  if(m == VIRUS){
    if(phaseMode == RESET)
      for(int k = VOICES; k < MAX_VOICES; ++k)
        osc[k]->reset();
    else
      randomisePhases(VOICES, MAX_VOICES);
  }else{
    for(int k = VOICES; k < MAX_VOICES; ++k)
      gain[k] = 0;
  }
}

void SupersawOscillator::setSampleRate(float value){
  sr = value;
  for(int k = 0; k < MAX_VOICES; ++k)
    osc[k]->setSampleRate(value);
  for(int k = 0; k < VIRUS_SAWS; ++k)
    drift[k]->setSampleRate(value);
}

void SupersawOscillator::setDetune(float x){
  detune = std::clamp(x, 0.0f, 1.0f);
  spread = detuneCurve(detune);
}

float SupersawOscillator::getOutputGain(int k) const {
  float t[MAX_VOICES];
  targets(t);
  return t[k];
}

void SupersawOscillator::setQuality(BlepOscillator::Quality q){
  for(int k = 0; k < MAX_VOICES; ++k)
    osc[k]->setQuality(q);
}

void SupersawOscillator::setDrift(float cents, float rate){
  driftCents = std::clamp(cents, 0.0f, Drift::MAX_CENTS);
  for(int k = 0; k < VIRUS_SAWS; ++k){
    drift[k]->setDetune(driftCents);
    drift[k]->setRate(rate);
  }
}

void SupersawOscillator::setSeed(uint32_t seed){
  rng.setSeed(seed);
  for(int k = 0; k < VIRUS_SAWS; ++k)
    drift[k]->setSeed(driftSeed(seed, k));
}

void SupersawOscillator::trigger(){
  if(phaseMode == RANDOM)
    randomisePhases(0, voiceCount());
  else if(phaseMode == RESET)
    reset();
}

void SupersawOscillator::setPhase(float p){
  for(int k = 0; k < MAX_VOICES; ++k)
    osc[k]->setPhase(p);
}

void SupersawOscillator::reset(){
  for(int k = 0; k < MAX_VOICES; ++k)
    osc[k]->reset();
  s1 = s2 = 0;
}

void SupersawOscillator::generate(FloatArray output){
  float* out = output.getData();
  size_t n = output.getSize();
  if(n == 0)
    return;
  const int voices = voiceCount();
  float target[MAX_VOICES];
  float inc[MAX_VOICES];
  targets(target);
  for(int k = 0; k < voices; ++k)
    inc[k] = (target[k] - gain[k]) / n;
  for(size_t i = 0; i < n; i += bufferSize)
    chunk(out + i, std::min(bufferSize, n - i), gain, inc);
  for(int k = 0; k < voices; ++k)
    gain[k] = target[k];
  if(highPass)
    filter(out, n, cutoff(freq));
}

SupersawOscillator* SupersawOscillator::create(float sr, size_t blockSize, uint32_t seed){
  blockSize = std::max(blockSize, (size_t)1);
  BlepOscillator** osc = new BlepOscillator*[MAX_VOICES];
  Drift** drift = new Drift*[VIRUS_SAWS];
  for(int k = 0; k < MAX_VOICES; ++k)
    osc[k] = BlepOscillator::create(sr);
  for(int k = 0; k < VIRUS_SAWS; ++k)
    drift[k] = Drift::create(sr);
  float* buffer = new float[blockSize];
  return new SupersawOscillator(sr, osc, drift, buffer, blockSize, seed);
}

void SupersawOscillator::destroy(SupersawOscillator* obj){
  for(int k = 0; k < MAX_VOICES; ++k)
    BlepOscillator::destroy(obj->osc[k]);
  for(int k = 0; k < VIRUS_SAWS; ++k)
    Drift::destroy(obj->drift[k]);
  delete[] obj->osc;
  delete[] obj->drift;
  delete[] obj->buffer;
  delete obj;
}
