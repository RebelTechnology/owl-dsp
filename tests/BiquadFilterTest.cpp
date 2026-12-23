// BiquadFilter.h comes first and alone, so this builds only if the header includes what it uses (MultiBiquadFilter
// processes AudioBuffers).
#include "BiquadFilter.h"
#include <cstdio>

// AudioBuffer's create(), destroy() and destructor are the host's (OwlProgram Source/Patch.cpp)
AudioBuffer::~AudioBuffer(){}

class TestBuffer : public AudioBuffer {
  float data[2][64];
public:
  FloatArray getSamples(int channel) override { return FloatArray(data[channel], 64); }
  int getChannels() override { return 2; }
  int getSize() override { return 64; }
  void clear() override { memset(data, 0, sizeof(data)); }
};

int main(){
  const float sr = 48000;
  StereoBiquadFilter* filter = StereoBiquadFilter::create(sr);
  filter->setLowPass(1000, FilterStage::BUTTERWORTH_Q);
  TestBuffer buffer;
  // a step settles at the low pass's unit DC gain on both channels
  for(int b = 0; b < 50; b++){
    buffer.getSamples(0).setAll(1.0f);
    buffer.getSamples(1).setAll(-1.0f);
    filter->process(buffer, buffer);
  }
  float left = buffer.getSamples(0)[63], right = buffer.getSamples(1)[63];
  StereoBiquadFilter::destroy(filter);
  if(fabsf(left - 1.0f) > 1e-3f || fabsf(right + 1.0f) > 1e-3f){
    fprintf(stderr, "BiquadFilterTest: step response settles at %g, %g, not 1, -1\n", left, right);
    return 1;
  }
  printf("BiquadFilterTest: passed\n");
  return 0;
}
