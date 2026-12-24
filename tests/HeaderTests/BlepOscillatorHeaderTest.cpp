// Compiled on its own by `make header-tests`: BlepOscillator.h must include what it uses.
#include "BlepOscillator.h"

void blepOscillatorHeaderTest(float* samples, float* fm, size_t len){
  BlepOscillator* osc = BlepOscillator::create(440, 48000);
  osc->setWaveform(BlepOscillator::PULSE);
  osc->setSyncMode(BlepOscillator::SYNC_HARD);
  osc->setSyncFrequency(220);
  osc->generate(FloatArray(samples, len), FloatArray(fm, len));
  BlepOscillator::destroy(osc);
}
