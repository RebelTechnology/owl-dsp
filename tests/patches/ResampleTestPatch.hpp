#include "TestPatch.hpp"
#include "Resample.h"

/*
 * Unit test for UpSampler and DownSampler (and the deprecated Resampler), 4x.
 * The filter is cheby1(2, 2, 0.25) per stage: 2 dB ripple, so a stage passes DC at -2 dB and peaks at 0 dB;
 * the gain lost to zero-stuffing is made up once, whatever the number of stages. Amplitudes are measured by
 * correlation over the settled second half of the output, a whole number of periods.
 */
static float resampleTestAmplitude(FloatArray a, float freq, float sr){
  double re = 0, im = 0;
  for(size_t i=0; i<a.getSize(); ++i){
    double w = 2*M_PI*freq*i/sr;
    re += a[i]*cos(w);
    im += a[i]*sin(w);
  }
  return 2*sqrt(re*re + im*im)/a.getSize();
}

static void resampleTestSine(FloatArray a, float freq, float sr){
  for(size_t i=0; i<a.getSize(); ++i)
    a[i] = sin(2*M_PI*freq*i/sr);
}

static float resampleTestMaxDifference(FloatArray a, FloatArray b){
  float d = 0;
  for(size_t i=0; i<a.getSize(); ++i)
    d = max(d, fabsf(a[i] - b[i]));
  return d;
}

static float resampleTestDb(float gain){
  return 20*log10f(gain);
}

class ResampleTestPatch : public TestPatch {
public:
  ResampleTestPatch(){
    const float sr = 48000;
    const size_t n = 4800; // 0.1 s: whole periods of every frequency used
    FloatArray in = FloatArray::create(n);
    FloatArray high = FloatArray::create(4*n);
    FloatArray out = FloatArray::create(n);
    for(int stages = 1; stages <= 4; ++stages){
      const float dc = powf(10, -2.0f*stages/20); // -2 dB a stage
      {
        TEST("DC gain");
        UpSampler* up = UpSampler::create(stages);
        DownSampler* down = DownSampler::create(stages);
        in.setAll(1);
        up->process(in, high);
        CHECK_CLOSE(high.subArray(2*n, 2*n).getMean(), dc, dc*0.001f);
        // not down->process(high): what is left of the image at sr ripples with a period of 4 samples, and
        // the downsampler keeps one phase of it
        high.setAll(1);
        down->process(high, out);
        CHECK_CLOSE(out.subArray(n/2, n/2).getMean(), dc, dc*0.001f);
        UpSampler::destroy(up);
        DownSampler::destroy(down);
      }
      for(float freq : {100.0f, 1000.0f, 5000.0f}){
        TEST("passband and images");
        UpSampler* up = UpSampler::create(stages);
        resampleTestSine(in, freq, sr);
        up->process(in, high);
        FloatArray settled = high.subArray(2*n, 2*n);
        // within the ripple
        float gain = resampleTestDb(resampleTestAmplitude(settled, freq, 4*sr));
        CHECK(gain > -2.05f*stages);
        CHECK(gain < 0.05f);
        // the first image, at sr - freq, down by at least 15 dB a stage (17 dB for 1 kHz and below)
        float image = resampleTestDb(resampleTestAmplitude(settled, sr - freq, 4*sr));
        CHECK(image < (freq > 1000 ? -15.0f : -17.0f)*stages);
        UpSampler::destroy(up);
      }
      for(float freq : {100.0f, 1000.0f, 5000.0f}){
        TEST("downsampling aliases");
        DownSampler* down = DownSampler::create(stages);
        // at 4*sr, a tone at sr - freq folds onto freq
        resampleTestSine(high, sr - freq, 4*sr);
        down->process(high, out);
        float alias = resampleTestDb(resampleTestAmplitude(out.subArray(n/2, n/2), freq, sr));
        CHECK(alias < (freq > 1000 ? -15.0f : -17.0f)*stages);
        // and the tone itself passes
        resampleTestSine(high, freq, 4*sr);
        down->process(high, out);
        float gain = resampleTestDb(resampleTestAmplitude(out.subArray(n/2, n/2), freq, sr));
        CHECK(gain > -2.05f*stages);
        CHECK(gain < 0.05f);
        DownSampler::destroy(down);
      }
    }
    {
      TEST("Resampler, as UpSampler and DownSampler");
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
      Resampler resampler(2);
#pragma GCC diagnostic pop
      UpSampler* up = UpSampler::create(2);
      DownSampler* down = DownSampler::create(2);
      FloatArray high2 = FloatArray::create(4*n);
      FloatArray out2 = FloatArray::create(n);
      resampleTestSine(in, 1000, sr);
      resampler.upsample(in, high);
      up->process(in, high2);
      CHECK_EQUAL(resampleTestMaxDifference(high, high2), 0);
      resampler.downsample(high, out);
      down->process(high2, out2);
      CHECK_EQUAL(resampleTestMaxDifference(out, out2), 0);
      UpSampler::destroy(up);
      DownSampler::destroy(down);
      FloatArray::destroy(high2);
      FloatArray::destroy(out2);
    }
    FloatArray::destroy(in);
    FloatArray::destroy(high);
    FloatArray::destroy(out);
  }
};
