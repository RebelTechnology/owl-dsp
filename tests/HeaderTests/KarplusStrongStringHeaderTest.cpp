// Compiled on its own by `make header-tests`: KarplusStrongString.h must include what it uses.
#include "KarplusStrongString.h"

void karplusStrongStringHeaderTest(const float* in, float* out, size_t len){
  KarplusStrongString* string = KarplusStrongString::create(48000, 20);
  string->setFrequency(220);
  string->setDecay(2);
  string->setDecayStretch(0.5f);
  string->setBrightness(0.7f);
  string->setPickPosition(0.2f);
  string->setPickDirection(0.3f);
  string->pluck(0.8f);
  string->process(in, out, len);
  string->generate(out, len);
  KarplusStrongString::destroy(string);
  KarplusStrongStringBank* bank = KarplusStrongStringBank::create(48000, 6, 40, len);
  bank->getString(0)->setFrequency(110);
  bank->setCoupling(0.1f);
  bank->setOutputGain(0.5f);
  bank->process(in, out, len);
  KarplusStrongStringBank::destroy(bank);
}
