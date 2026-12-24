// Compiled on its own by `make header-tests`: TransistorLadderFilter.h must include what it uses.
#include "TransistorLadderFilter.h"

void transistorLadderFilterHeaderTest(float* in, float* out, const float* cutoff, size_t len){
  TransistorLadderFilter* ladder = TransistorLadderFilter::create(48000.0f);
  ladder->setMode(TransistorLadderFilter::HQ);
  ladder->setOversampling(true);
  ladder->process(in, out, len);
  ladder->process(in, out, cutoff, len);
  TransistorLadderFilter::destroy(ladder);
}
