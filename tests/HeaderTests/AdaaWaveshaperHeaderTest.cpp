// Compiled on its own by `make header-tests`: AdaaWaveshaper.h must include what it uses.
#include "AdaaWaveshaper.h"

void adaaWaveshaperHeaderTest(const float* input, float* buffer, size_t len){
  AdaaWaveshaper* adaa = AdaaWaveshaper::create(AdaaWaveshaper::TANH);
  adaa->process(input, buffer, len);
  AdaaWaveshaper::destroy(adaa);
}
