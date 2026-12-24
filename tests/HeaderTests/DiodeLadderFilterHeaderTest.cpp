// Compiled on its own by `make header-tests`: DiodeLadderFilter.h must include what it uses.
#include "DiodeLadderFilter.h"

void diodeLadderFilterHeaderTest(float* in, float* out, size_t len){
  DiodeLadderFilter* filter = DiodeLadderFilter::create(48000);
  filter->setCutoff(800);
  filter->setResonance(0.9f);
  filter->process(FloatArray(in, len), FloatArray(out, len));
  DiodeLadderFilter::destroy(filter);
}
