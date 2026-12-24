// Compiled on its own by `make header-tests`: SupersawOscillator.h must include what it uses.
#include "SupersawOscillator.h"

void supersawOscillatorHeaderTest(float* samples, size_t len){
  SupersawOscillator* saw = SupersawOscillator::create(48000, len, 1);
  saw->setFrequency(220);
  saw->setDetune(0.5f);
  saw->setMix(0.75f);
  saw->setDrift(5);
  saw->setHighPass(true);
  saw->trigger();
  saw->generate(FloatArray(samples, len));
  saw->setMode(SupersawOscillator::VIRUS);
  saw->setDensity(0.5f);
  saw->setSubLevel(0.5f);
  saw->generate(FloatArray(samples, len));
  SupersawOscillator::destroy(saw);
}
