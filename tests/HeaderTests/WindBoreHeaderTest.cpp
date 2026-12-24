// Compiled on its own by `make header-tests`: WindBore.h must include what it uses.
#include "WindBore.h"

void windBoreHeaderTest(const float* in, float* out, size_t len){
  WindBore* bore = WindBore::create(48000, 20);
  bore->setExcitation(WindBore::JET);
  bore->setFrequency(220);
  bore->setReflection(0.95f);
  bore->setBrightness(0.3f);
  bore->setReedTable(0.7f, -0.3f);
  bore->setJetRatio(0.5f);
  bore->setJetOffset(0.2f);
  bore->setNoise(0.1f);
  bore->setPressure(0.7f);
  bore->setSeed(1);
  bore->process(in, nullptr, out, len);
  bore->generate(out, len);
  out[0] += bore->getThreshold() + bore->getLoopGain(0.7f) + bore->getJetDelay();
  bore->reset();
  WindBore::destroy(bore);
}
