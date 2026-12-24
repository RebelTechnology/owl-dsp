// Compiled on its own by `make header-tests`: Adaa.h must include what it uses.
#include "Adaa.h"

void adaaHeaderTest(const float* input, float* buffer, size_t len){
  Adaa* adaa = Adaa::create(Adaa::TANH);
  adaa->process(input, buffer, len);
  Adaa::destroy(adaa);
}
