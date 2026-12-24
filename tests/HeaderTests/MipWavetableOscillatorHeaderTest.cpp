// Compiled on its own by `make header-tests`: MipWavetableOscillator.h must include what it uses.
#include "MipWavetableOscillator.h"

void mipWavetableOscillatorHeaderTest(float* samples, float* fm, size_t len, const void* wav, size_t bytes){
  MipWavetableOscillator* osc = MipWavetableOscillator::create(48000, 64, 256);
  osc->loadWav(wav, bytes);
  osc->setFrequency(440);
  osc->setPosition(0.5f);
  osc->generate(FloatArray(samples, len), FloatArray(fm, len));
  MipWavetableOscillator::destroy(osc);
}
