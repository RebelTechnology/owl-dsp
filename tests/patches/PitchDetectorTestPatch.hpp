#include "TestPatch.hpp"
#include "PitchDetector.h"

/*
 * Unit test for FourierPitchDetector and ZeroCrossingPitchDetector, on sines at 48 kHz fed in blocks of 64.
 * FourierPitchDetector interpolates the spectral peak: from 100 Hz to 2 kHz it is within 0.75 Hz with a
 * 1024-point FFT, halving with each doubling of the size.
 */
static void pitchTestSine(FloatArray a, float freq, float sr, size_t offset, float amplitude=1){
  for(size_t i=0; i<a.getSize(); ++i)
    a[i] = amplitude*sin(2*M_PI*freq*(i+offset)/sr);
}

class PitchDetectorTestPatch : public TestPatch {
public:
  static constexpr float sr = 48000;
  static constexpr size_t bs = 64;
  FloatArray block;
  float fourier(int fftSize, float freq, bool whole=false){
    FourierPitchDetector pd(fftSize, sr);
    pd.setMinFrequency(50);
    pd.setMaxFrequency(4000);
    if(whole){ // a block the size of the FFT goes straight in
      FloatArray a = FloatArray::create(fftSize);
      pitchTestSine(a, freq, sr, 0);
      CHECK_EQUAL(pd.process(a), 1);
      FloatArray::destroy(a);
      return pd.computeFrequency();
    }
    float estimate = -1;
    for(int offset = 0; offset < fftSize; offset += bs){
      pitchTestSine(block, freq, sr, offset);
      int done = pd.process(block);
      CHECK_EQUAL(done, offset + bs == (size_t)fftSize ? 1 : 0);
      if(done)
        estimate = pd.computeFrequency();
    }
    return estimate;
  }
  PitchDetectorTestPatch(){
    block = FloatArray::create(bs);
    {
      TEST("FourierPitchDetector");
      for(int fftSize : {1024, 2048, 4096}){
        const float tolerance = 0.76f*1024/fftSize;
        for(float freq = 100; freq <= 2000; freq *= 1.037f)
          CHECK_CLOSE(fourier(fftSize, freq), freq, tolerance);
        CHECK_CLOSE(fourier(fftSize, 440, true), fourier(fftSize, 440), 1e-3f);
      }
    }
    {
      TEST("FourierPitchDetector out of range");
      CHECK_EQUAL(fourier(1024, 20), 0); // below the minimum: the peak is at the edge of the band
    }
    {
      TEST("FourierPitchDetector default band");
      FourierPitchDetector pd(1024, sr);
      for(int offset = 0; offset < 1024; offset += bs){
        pitchTestSine(block, 1000, sr, offset);
        pd.process(block);
      }
      CHECK_CLOSE(pd.computeFrequency(), 1000, 0.76f);
    }
    for(float freq : {50.0f, 110.0f, 440.0f, 1000.0f, 3000.0f}){
      TEST("ZeroCrossingPitchDetector");
      ZeroCrossingPitchDetector zc(sr, bs);
      for(size_t offset = 0; offset < sr/2; offset += bs){
        pitchTestSine(block, freq, sr, offset);
        zc.process(block);
      }
      CHECK_CLOSE(zc.getFrequency(), freq, freq*1e-4f);
    }
    {
      TEST("ZeroCrossingPitchDetector, two at once");
      ZeroCrossingPitchDetector a(sr, bs), b(sr, bs);
      FloatArray block2 = FloatArray::create(bs);
      for(size_t offset = 0; offset < sr/2; offset += bs){
        pitchTestSine(block, 220, sr, offset);
        a.process(block);
        pitchTestSine(block2, 330, sr, offset);
        b.process(block2);
      }
      CHECK_CLOSE(a.getFrequency(), 220, 220*1e-4f);
      CHECK_CLOSE(b.getFrequency(), 330, 330*1e-4f);
      FloatArray::destroy(block2);
    }
    {
      TEST("ZeroCrossingPitchDetector filters");
      // a 15 kHz tone at half the level adds zero crossings, unless the low-pass (1440 Hz) takes it out
      ZeroCrossingPitchDetector zc(sr, bs);
      FloatArray hf = FloatArray::create(bs);
      for(size_t offset = 0; offset < sr/2; offset += bs){
        pitchTestSine(block, 440, sr, offset);
        pitchTestSine(hf, 15000, sr, offset, 0.5f);
        block.add(hf);
        zc.process(block);
      }
      CHECK_CLOSE(zc.getFrequency(), 440, 440*1e-3f);
      FloatArray::destroy(hf);
      // the stages: low-pass, then high-pass (48 Hz), at their cutoffs
      BiquadFilter* filter = zc.getFilter();
      REQUIRE(filter->getStages() == 2);
      float expected[5];
      FilterStage::setLowPass(expected, 0.03f*float(M_PI), FilterStage::BUTTERWORTH_Q);
      for(int i = 0; i < 5; ++i)
        CHECK_CLOSE(filter->getFilterStage(0).getCoefficients()[i], expected[i], 1e-6f);
      FilterStage::setHighPass(expected, 0.001f*float(M_PI), FilterStage::BUTTERWORTH_Q);
      for(int i = 0; i < 5; ++i)
        CHECK_CLOSE(filter->getFilterStage(1).getCoefficients()[i], expected[i], 1e-6f);
    }
    FloatArray::destroy(block);
  }
};
