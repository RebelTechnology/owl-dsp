#include "AudioBuffer.h"
#include "MemoryBuffer.hpp"

AudioBuffer::~AudioBuffer(){}

AudioBuffer* AudioBuffer::create(int channels, int samples){
  return new ManagedMemoryBuffer(channels, samples);
}

void AudioBuffer::destroy(AudioBuffer* buffer){
  delete buffer;
}
