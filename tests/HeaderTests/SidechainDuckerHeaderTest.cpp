// Compiled on its own by `make header-tests`: SidechainDucker.h must include what it uses.
#include "SidechainDucker.h"

void sidechainDuckerHeaderTest(const float* sidechain, float* buffer, size_t len){
  SidechainDucker* ducker = SidechainDucker::create(48000);
  ducker->process(sidechain, buffer, buffer, len);
  SidechainDucker::destroy(ducker);
}
