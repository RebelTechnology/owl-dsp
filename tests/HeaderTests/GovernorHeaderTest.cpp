// Compiled on its own by `make header-tests`: Governor.h must include what it uses.
#include "Governor.h"

void governorHeaderTest(const float* input, float* buffer, size_t len){
  Governor* governor = Governor::create(48000);
  governor->process(input, buffer, len);
  Governor::destroy(governor);
}
