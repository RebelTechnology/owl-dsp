// Compiled on its own by `make header-tests`: BuchlaWavefolder.h must include what it uses.
#include "BuchlaWavefolder.h"

void buchlaWavefolderHeaderTest(float* in, float* out, const float* drive, size_t len){
  BuchlaWavefolder* folder = BuchlaWavefolder::create(48000.0f);
  folder->setDrive(4.0f);
  folder->setTone(false);
  folder->setOrder(2);
  folder->process(in, out, len);
  folder->process(in, out, drive, len);
  BuchlaWavefolder::destroy(folder);
}
