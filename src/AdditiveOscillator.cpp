#include "AdditiveOscillator.h"

AdditiveOscillator::AdditiveOscillator(float sr, size_t size, State* state, Partial* partial, uint32_t* list,
                                       float* ramp, float* goal)
  : sr(sr), size(size), cutoff(DEFAULT_CUTOFF * sr), state(state), partial(partial),
    list(list), ramp(ramp), goal(goal) {
  for(size_t k = 0; k < size; ++k){
    state[k] = {1, 0, 0, 0};
    partial[k] = {1, (float)(k + 1), 0, 0, nullptr, 0, 0};
  }
}

float AdditiveOscillator::sine(float u){
  float u2 = u * u;
  return u * (1 + u2 * (-1.0f / 6 + u2 * (1.0f / 120 + u2 * (-1.0f / 5040 +
              u2 * (1.0f / 362880 + u2 * (-1.0f / 39916800))))));
}

void AdditiveOscillator::retune(size_t k, float e){
  State& s = state[k];
  Partial& p = partial[k];
  float d = s.x - s.y;
  float m = 2 - s.e;
  if(e == s.e){
    // (x^2 + y^2 - e x y) / cos^2(w / 2)
    float inv = (d * d + m * s.x * s.y) * p.ich * p.ich;
    float g = 1.5f - 0.5f * inv;
    s.x *= g;
    s.y *= g;
  }else{
    float c = (d + 0.5f * m * s.y) * p.ich; // cos(theta)
    float y = s.y;
    float g = 1.5f - 0.5f * (c * c + y * y);
    c *= g;
    y *= g;
    float ch = 0.5f * sqrtf(std::max((2 - e) * (2 + e), 1e-12f));
    s.x = c * ch + y * 0.5f * e;
    s.y = y;
    s.e = e;
    p.ich = 1 / ch;
  }
}

void AdditiveOscillator::envelope(Partial& p, float t, float& r, float& a){
  const float* e = p.env;
  uint32_t last = p.points - 1;
  while(p.seg < last && e[3 * (p.seg + 1)] <= t)
    p.seg++;
  const float* b = e + 3 * p.seg;
  if(p.seg == last || t <= b[0]){
    r = b[1];
    a = b[2];
  }else{
    float d = b[3] - b[0];
    float m = d > 0 ? (t - b[0]) / d : 1;
    r = b[1] + m * (b[4] - b[1]);
    a = b[2] + m * (b[5] - b[2]);
  }
}

void AdditiveOscillator::render(float* out, size_t n, float scale){
  for(size_t i = 0; i < n; ++i)
    out[i] = 0;
  if(n == 0)
    return;
  frac += n * rate;
  uint32_t step = (uint32_t)frac;
  whole += step;
  frac -= step;
  const float t = envelopeTime();
  const float inv = 1.0f / n;
  const float lim = cutoff;
  const float w = (float)M_PI / sr;
  size_t visit = std::max(span, count);
  size_t hi = 0;
  active = 0;
  for(size_t k = 0; k < visit; ++k){
    State& s = state[k];
    Partial& p = partial[k];
    float target = 0, f = p.hz;
    if(k < count){
      float r = p.ratio, a = 1;
      if(p.env)
        envelope(p, t, r, a);
      f = freq * scale * r;
      target = p.gain * a;
    }
    // NaN culled too: a negative inharmonicity gives NaN ratios (fabs_below(): under -ffast-math a float compare
    // can let NaN through)
    bool culled = !fabs_below(f, lim);
    if(culled)
      target = 0;
    if(snap)
      s.amp = target;
    if(s.amp == 0 && target == 0)
      continue;
    // a culled partial fades out at the frequency it had
    if(culled || (f == p.hz && !rated))
      retune(k, s.e);
    else{
      retune(k, 2 * sine(w * f));
      p.hz = f;
    }
    list[active] = (uint32_t)k;
    ramp[active] = (target - s.amp) * inv;
    goal[active] = target;
    active++;
    hi = k + 1;
  }
  span = hi;
  snap = false;
  rated = false;
  size_t j = 0;
  // four partials at a time: four independent recurrences hide the
  // multiply-add latency each one's x -> y -> x chain waits on
  for(; j + 3 < active; j += 4){
    State& a = state[list[j]];
    State& b = state[list[j + 1]];
    State& c = state[list[j + 2]];
    State& d = state[list[j + 3]];
    float xa = a.x, ya = a.y, ea = a.e, ga = a.amp, da = ramp[j];
    float xb = b.x, yb = b.y, eb = b.e, gb = b.amp, db = ramp[j + 1];
    float xc = c.x, yc = c.y, ec = c.e, gc = c.amp, dc = ramp[j + 2];
    float xd = d.x, yd = d.y, ed = d.e, gd = d.amp, dd = ramp[j + 3];
    if(da == 0 && db == 0 && dc == 0 && dd == 0){
      for(size_t i = 0; i < n; ++i){
        out[i] += (ga * ya + gb * yb) + (gc * yc + gd * yd);
        xa -= ea * ya;
        xb -= eb * yb;
        xc -= ec * yc;
        xd -= ed * yd;
        ya += ea * xa;
        yb += eb * xb;
        yc += ec * xc;
        yd += ed * xd;
      }
    }else{
      for(size_t i = 0; i < n; ++i){
        out[i] += (ga * ya + gb * yb) + (gc * yc + gd * yd);
        xa -= ea * ya;
        xb -= eb * yb;
        xc -= ec * yc;
        xd -= ed * yd;
        ya += ea * xa;
        yb += eb * xb;
        yc += ec * xc;
        yd += ed * xd;
        ga += da;
        gb += db;
        gc += dc;
        gd += dd;
      }
    }
    a.amp = goal[j];
    b.amp = goal[j + 1];
    c.amp = goal[j + 2];
    d.amp = goal[j + 3];
    a.x = xa;
    a.y = ya;
    b.x = xb;
    b.y = yb;
    c.x = xc;
    c.y = yc;
    d.x = xd;
    d.y = yd;
  }
  for(; j + 1 < active; j += 2){
    State& a = state[list[j]];
    State& b = state[list[j + 1]];
    float xa = a.x, ya = a.y, ea = a.e, ga = a.amp, da = ramp[j];
    float xb = b.x, yb = b.y, eb = b.e, gb = b.amp, db = ramp[j + 1];
    if(da == 0 && db == 0){
      for(size_t i = 0; i < n; ++i){
        out[i] += ga * ya + gb * yb;
        xa -= ea * ya;
        ya += ea * xa;
        xb -= eb * yb;
        yb += eb * xb;
      }
    }else{
      for(size_t i = 0; i < n; ++i){
        out[i] += ga * ya + gb * yb;
        xa -= ea * ya;
        ya += ea * xa;
        xb -= eb * yb;
        yb += eb * xb;
        ga += da;
        gb += db;
      }
    }
    a.x = xa;
    a.y = ya;
    a.amp = goal[j];
    b.x = xb;
    b.y = yb;
    b.amp = goal[j + 1];
  }
  if(j < active){
    State& a = state[list[j]];
    float xa = a.x, ya = a.y, ea = a.e, ga = a.amp, da = ramp[j];
    for(size_t i = 0; i < n; ++i){
      out[i] += ga * ya;
      xa -= ea * ya;
      ya += ea * xa;
      ga += da;
    }
    a.x = xa;
    a.y = ya;
    a.amp = goal[j];
  }
}

void AdditiveOscillator::setAmplitudes(const float* amplitudes, size_t n){
  n = std::min(n, size);
  for(size_t k = 0; k < n; ++k)
    partial[k].gain = amplitudes[k];
  count = n;
}

void AdditiveOscillator::setHarmonics(size_t n, float inharmonicity){
  n = std::min(n, size);
  for(size_t k = 0; k < n; ++k){
    float h = (float)(k + 1);
    partial[k].ratio = h * sqrtf(1 + inharmonicity * h * h);
  }
  count = n;
}

bool AdditiveOscillator::loadAnalysis(const float* data, size_t len){
  if(data == nullptr || len < 1)
    return false;
  float pf = data[0];
  if(!is_finite(pf) || !(pf >= 1 && pf <= (float)size) || pf != (float)(size_t)pf)
    return false;
  size_t np = (size_t)pf;
  if(len < 1 + np)
    return false;
  size_t at = 1 + np;
  for(size_t k = 0; k < np; ++k){
    float nf = data[1 + k];
    if(!fabs_below(nf, 16777216.0f) || !(nf >= 1) || nf != (float)(size_t)nf)
      return false;
    size_t pts = (size_t)nf;
    if(at + 3 * pts > len)
      return false;
    const float* e = data + at;
    for(size_t i = 0; i < pts; ++i){
      float tm = e[3 * i], r = e[3 * i + 1], a = e[3 * i + 2];
      if(!(is_finite(tm) && is_finite(r) && is_finite(a)))
        return false;
      // and below 1e30, so that the envelopes' differences and the partials' products stay finite
      if(!(fabsf(tm) < 1e30f && fabsf(r) < 1e30f && fabsf(a) < 1e30f))
        return false;
      if(i > 0 && !(tm >= e[3 * i - 3]))
        return false;
    }
    at += 3 * pts;
  }
  if(at != len)
    return false;
  at = 1 + np;
  for(size_t k = 0; k < np; ++k){
    Partial& p = partial[k];
    p.env = data + at;
    p.points = (uint32_t)data[1 + k];
    p.seg = 0;
    p.gain = 1;
    at += 3 * p.points;
  }
  for(size_t k = np; k < size; ++k)
    partial[k].env = nullptr;
  count = np;
  trigger();
  return true;
}

void AdditiveOscillator::clearAnalysis(){
  for(size_t k = 0; k < size; ++k)
    partial[k].env = nullptr;
}

void AdditiveOscillator::trigger(){
  whole = 0;
  frac = 0;
  for(size_t k = 0; k < size; ++k)
    partial[k].seg = 0;
}

void AdditiveOscillator::setPhase(float phase){
  for(size_t k = 0; k < size; ++k){
    Partial& p = partial[k];
    float r = freq != 0 && p.hz != 0 ? p.hz / freq : p.ratio;
    float th = r * phase;
    if(!is_finite(th)) // a ratio and a phase whose product passes FLT_MAX: no phase to keep
      th = 0;
    float c = cosf(th), y = sinf(th);
    state[k].y = y;
    state[k].x = c / p.ich + y * 0.5f * state[k].e;
  }
}

float AdditiveOscillator::getPhase(){
  if(size == 0)
    return 0;
  const State& s = state[0];
  const Partial& p = partial[0];
  float th = atan2f(s.y, (s.x - s.y + 0.5f * (2 - s.e) * s.y) * p.ich);
  return th < 0 ? th + 2 * (float)M_PI : th;
}

void AdditiveOscillator::reset(){
  for(size_t k = 0; k < size; ++k){
    state[k].y = 0;
    state[k].x = 1 / partial[k].ich;
  }
  trigger();
  snap = true;
}

void AdditiveOscillator::generate(FloatArray output, FloatArray fm){
  size_t n = std::min(output.getSize(), fm.getSize());
  float m = 0;
  for(size_t i = 0; i < n; ++i)
    m += fm[i];
  render(output.getData(), output.getSize(), n ? 1 + m / n : 1);
}

AdditiveOscillator* AdditiveOscillator::create(float sr, size_t partials){
  // the per-sample state first, so that it takes the fastest heap segment
  State* state = new State[partials];
  Partial* partial = new Partial[partials];
  uint32_t* list = new uint32_t[partials];
  float* ramp = new float[partials];
  float* goal = new float[partials];
  return new AdditiveOscillator(sr, partials, state, partial, list, ramp, goal);
}

void AdditiveOscillator::destroy(AdditiveOscillator* obj){
  delete[] obj->state;
  delete[] obj->partial;
  delete[] obj->list;
  delete[] obj->ramp;
  delete[] obj->goal;
  delete obj;
}
