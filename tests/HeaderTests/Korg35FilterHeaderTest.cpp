// Compiled on its own by `make header-tests`: Korg35Filter.h must include what it uses.
#include "Korg35Filter.h"

void korg35FilterHeaderTest(float* in, float* out, const float* cutoff, size_t len){
  Korg35Filter* filter = Korg35Filter::create(48000.0f);
  filter->setMode(Korg35Filter::HIGHPASS);
  filter->process(in, out, len);
  filter->process(in, out, cutoff, len);
  Korg35Filter::destroy(filter);
}
