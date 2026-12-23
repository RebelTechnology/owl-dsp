// Checks that the library builds and links on its own and that a few blocks from each area work.
#include <cstdio>
#include "OwlDsp.h"

static int failures = 0;

#define CHECK(cond) do { if(!(cond)){ fprintf(stderr, "%s:%d: CHECK(%s) failed\n", __FILE__, __LINE__, #cond); \
      failures++; } } while(0)
#define CHECK_CLOSE(a, b, tol) do { float a_ = (a), b_ = (b); if(!(fabsf(a_ - b_) <= (tol))){ \
      fprintf(stderr, "%s:%d: %s = %g, %s = %g, tolerance %g\n", __FILE__, __LINE__, #a, a_, #b, b_, \
              (double)(tol)); failures++; } } while(0)

static void testFloatArray(){
  FloatArray a = FloatArray::create(64);
  for(size_t i = 0; i < a.getSize(); i++)
    a[i] = i < 32 ? 1.0f : -1.0f;
  CHECK_CLOSE(a.getMean(), 0.0f, 1e-6f);
  CHECK_CLOSE(a.getRms(), 1.0f, 1e-6f);
  CHECK_CLOSE(a.getMaxValue(), 1.0f, 0.0f);
  FloatArray::destroy(a);
}

static void testComplexFloatArray(){
  ComplexFloatArray empty;
  CHECK_CLOSE(empty.getMaxMagnitudeValue(), 0.0f, 0.0f);
  ComplexFloatArray c = ComplexFloatArray::create(4);
  c.clear();
  c[2].re = 3.0f;
  c[2].im = 4.0f;
  CHECK_CLOSE(c.getMaxMagnitudeValue(), 5.0f, 1e-5f);
  ComplexFloatArray::destroy(c);
}

static void testFft(){
  const size_t n = 256;
  FastFourierTransform* fft = FastFourierTransform::create(n);
  FloatArray in = FloatArray::create(n);
  FloatArray out = FloatArray::create(n);
  ComplexFloatArray spectrum = ComplexFloatArray::create(n);
  for(size_t i = 0; i < n; i++)
    in[i] = sinf(2.0f * float(M_PI) * 8.0f * i / n);
  fft->fft(in, spectrum);
  size_t peak = 0;
  for(size_t i = 1; i < n / 2; i++)
    if(spectrum[i].getMagnitude() > spectrum[peak].getMagnitude())
      peak = i;
  CHECK(peak == 8);
  fft->ifft(spectrum, out);
  float maxError = 0.0f;
  for(size_t i = 0; i < n; i++)
    maxError = fmaxf(maxError, fabsf(out[i] - in[i]));
  CHECK_CLOSE(maxError, 0.0f, 1e-4f);
  ComplexFloatArray::destroy(spectrum);
  FloatArray::destroy(out);
  FloatArray::destroy(in);
  FastFourierTransform::destroy(fft);
}

static void testBiquad(){
  const float sr = 48000.0f;
  BiquadFilter* lowpass = BiquadFilter::create(sr);
  lowpass->setLowPass(1000.0f, FilterStage::BUTTERWORTH_Q);
  FloatArray block = FloatArray::create(4800);
  block.setAll(1.0f);
  lowpass->process(block, block);
  CHECK_CLOSE(block[block.getSize() - 1], 1.0f, 1e-3f); // unity gain at DC
  for(size_t i = 0; i < block.getSize(); i++)
    block[i] = (i & 1) ? -1.0f : 1.0f; // Nyquist
  lowpass->process(block, block);
  CHECK_CLOSE(block[block.getSize() - 1], 0.0f, 1e-3f);
  FloatArray::destroy(block);
  BiquadFilter::destroy(lowpass);
}

static void testCircularBuffer(){
  CircularFloatBuffer* delay = CircularFloatBuffer::create(16);
  for(int i = 0; i < 10; i++)
    delay->write(float(i));
  CHECK_CLOSE(delay->read(), 0.0f, 0.0f);
  CHECK_CLOSE(delay->read(), 1.0f, 0.0f);
  CHECK(delay->getReadCapacity() == 8);
  CircularFloatBuffer::destroy(delay);
}

// with the small tables (FastPowTable.h, FastLogTable.h): OwlProgram's FastExpTestPatch accepts 0.544% relative error
static void testFastMaths(){
  for(float x = -4.0f; x <= 4.0f; x += 0.125f)
    CHECK_CLOSE(fast_expf(x) / expf(x), 1.0f, 0.00544f);
  for(float x = 0.1f; x <= 100.0f; x *= 1.5f)
    CHECK_CLOSE(fast_log2f(x), log2f(x), 0.005f);
}

int main(){
  testFloatArray();
  testComplexFloatArray();
  testFft();
  testBiquad();
  testCircularBuffer();
  testFastMaths();
  if(failures){
    fprintf(stderr, "LibraryTest: %d checks failed\n", failures);
    return 1;
  }
  printf("LibraryTest: passed\n");
  return 0;
}
