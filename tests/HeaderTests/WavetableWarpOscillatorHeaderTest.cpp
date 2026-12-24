// Compiled on its own by `make header-tests`: WavetableWarpOscillator.h must include what it uses.
#include "WavetableWarpOscillator.h"

void wavetableWarpOscillatorHeaderTest(float* samples, float* fm, size_t len){
  MipWavetableOscillator* bank = MipWavetableOscillator::create(48000, 4, 256);
  WavetableWarpOscillator* osc = WavetableWarpOscillator::create(bank);
  osc->setMode(WavetableWarpOscillator::SYNC);
  osc->setAmount(0.5f);
  osc->setFrequency(440);
  osc->generate(FloatArray(samples, len), FloatArray(fm, len));
  WavetableWarpOscillator::destroy(osc);
  MipWavetableOscillator::destroy(bank);
}
