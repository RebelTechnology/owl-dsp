#include "AdaaWaveshaper.h"

template<class M>
void AdaaWaveshaper::run(const float* input, float* output, size_t len, M m){
  float b = x1;
  for(size_t i = 0; i < len; ++i){
    float a = input[i];
    output[i] = m(this, a, b);
    b = a;
  }
  x1 = b;
}

void AdaaWaveshaper::process(const float* input, float* output, size_t len){
  if(!adaa){
    if(len)
      x1 = input[len - 1];
    switch(curve){
    case TANH:
      for(size_t i = 0; i < len; ++i)
        output[i] = tanhf(input[i]);
      break;
    case HARD_CLIP:
      for(size_t i = 0; i < len; ++i)
        output[i] = clip(input[i]);
      break;
    default:
      for(size_t i = 0; i < len; ++i)
        output[i] = lut(input[i]);
      break;
    }
    return;
  }
  switch(curve){
  case TANH: {
    // meanTanh, with each sample's log term carried to the next
    float b = x1, lb = logTerm(b);
    for(size_t i = 0; i < len; ++i){
      float a = input[i], la = logTerm(a), d = a - b;
      output[i] = fabsf(d) < EPSILON ? tanhf(0.5f * (a + b))
        : ((fabsf(a) - fabsf(b)) + (la - lb)) / d;
      b = a;
      lb = la;
    }
    x1 = b;
    break;
  }
  case HARD_CLIP:
    run(input, output, len, [](const AdaaWaveshaper*, float a, float b){ return meanClip(a, b); });
    break;
  default:
    run(input, output, len, [](const AdaaWaveshaper* p, float a, float b){ return p->meanLut(a, b); });
    break;
  }
}

AdaaWaveshaper* AdaaWaveshaper::create(Curve curve){
  return new AdaaWaveshaper(curve);
}

AdaaWaveshaper* AdaaWaveshaper::create(const float* table, size_t size, float range){
  AdaaWaveshaper* obj = new AdaaWaveshaper(TANH);
  obj->allocate(size, range);
  for(int i = 0; i < obj->n; ++i)
    obj->f[i] = (size_t)i < size ? table[i] : size ? table[size - 1] : 0.0f;
  obj->integrate();
  return obj;
}

AdaaWaveshaper* AdaaWaveshaper::create(float (*function)(float), size_t size, float range){
  AdaaWaveshaper* obj = new AdaaWaveshaper(TANH);
  obj->allocate(size, range);
  for(int i = 0; i < obj->n; ++i)
    obj->f[i] = function(obj->node(i));
  obj->integrate();
  return obj;
}

void AdaaWaveshaper::destroy(AdaaWaveshaper* obj){
  delete[] obj->f;
  delete[] obj->F;
  delete obj;
}

void AdaaWaveshaper::allocate(size_t size, float range){
  curve = LUT;
  n = size < 2 ? 2 : (int)size;
  // within 1e-20 to 1e30, so that a table position and the integrals stay finite for input up to +-1e6
  R = range > 0.0f ? std::clamp(range, 1e-20f, 1e30f) : 1.0f;
  h = 2.0f * R / (n - 1);
  invh = 1.0f / h;
  f = new float[n];
  F = new float[n];
}

// exact for the linear interpolation: the trapezoid rule, in double
void AdaaWaveshaper::integrate(){
  double sum = 0.0;
  F[0] = 0.0f;
  for(int i = 1; i < n; ++i){
    sum += 0.5 * (double)h * ((double)f[i - 1] + (double)f[i]);
    F[i] = (float)sum;
  }
}
