/*
 * Host micro-benchmark: SidechainDucker (SidechainDucker.h) at block size 32, mono and
 * stereo linked, with a sidechain below the threshold (idle), inside the
 * knee and above it, against an inline gain multiply. Prints ns per sample
 * and, on x86-64, TSC cycles per sample (the TSC counts at its nominal
 * rate, not the core clock, so treat the cycles as a scaled ns figure).
 * Relative figures for one machine only, not a device's CPU.
 *
 * Built by `make bench` (BENCHFLAGS); build and run from the owl-dsp directory:
 *
 *   make bench && build/native/bench/SidechainDuckerBench
 */
#include <stdio.h>
#include <stdlib.h>
#include <chrono>
#if defined(__x86_64__)
#include <x86intrin.h>
#endif
#include "SidechainDucker.h"

extern "C" void assert_failed(const char* msg, const char* location, int line){
  printf("assert failed: %s %s %d\n", msg, location, line);
  exit(1);
}

static const float SR = 48000;
static const size_t BLOCK = 32;
static const long SAMPLES = 48000L * 200;
static volatile float sink;

static uint64_t ticks(){
#if defined(__x86_64__)
  return __rdtsc();
#else
  return 0;
#endif
}

struct Cost {
  double ns, cycles;
};

// the best of five runs of SAMPLES samples of block(sidechain, wet, wetR),
// per sample; the stereo form ducks wet and wetR in place, towards 0 (no
// denormals: -ffast-math links in flush-to-zero)
template<class F>
static Cost perSample(float amp, F block){
  // a 1 kHz sidechain (48 samples a period) repeats every 3 blocks
  static float sc[3][BLOCK], wet[BLOCK], wetR[BLOCK];
  for(size_t b = 0; b < 3; ++b)
    for(size_t i = 0; i < BLOCK; ++i)
      sc[b][i] = amp * sinf(2 * M_PI * (b * BLOCK + i) / 48.0f);
  for(size_t i = 0; i < BLOCK; ++i)
    wet[i] = wetR[i] = 0.5f;
  Cost best = {1e30, 1e30};
  for(int rep = 0; rep < 5; ++rep){
    auto start = std::chrono::steady_clock::now();
    uint64_t t0 = ticks();
    for(long i = 0, b = 0; i < SAMPLES; i += BLOCK, b = b == 2 ? 0 : b + 1){
      block(sc[b], wet, wetR);
      sink = wet[0];
    }
    uint64_t t1 = ticks();
    std::chrono::duration<double, std::nano> dt = std::chrono::steady_clock::now() - start;
    best.ns = dt.count() / SAMPLES < best.ns ? dt.count() / SAMPLES : best.ns;
    best.cycles = (double)(t1 - t0) / SAMPLES < best.cycles ? (double)(t1 - t0) / SAMPLES : best.cycles;
  }
  return best;
}

int main(){
  SidechainDucker* mono = SidechainDucker::create(SR);
  SidechainDucker* stereo = SidechainDucker::create(SR);
  auto gain = [](float* sc, float* wet, float*){
    for(size_t i = 0; i < BLOCK; ++i)
      wet[i] *= 0.999f + 0.001f * sc[i];
  };
  static float out[BLOCK];
  auto duckMono = [mono](float* sc, float* wet, float*){
    mono->process(sc, wet, out, BLOCK);
    sink = out[0];
  };
  auto duckStereo = [stereo](float* sc, float* wet, float* wetR){
    stereo->process(sc, sc, wet, wetR, BLOCK);
  };

  // threshold 0.1, knee to 0.4: 0.05 is idle, 0.2 inside the knee, 0.8 above
  struct { const char* name; float amp; Cost c; } rows[] = {
    {"gain multiply, inline", 0.8f, perSample(0.8f, gain)},
    {"SidechainDucker mono, idle", 0.05f, perSample(0.05f, duckMono)},
    {"SidechainDucker mono, knee", 0.2f, perSample(0.2f, duckMono)},
    {"SidechainDucker mono, ducked", 0.8f, perSample(0.8f, duckMono)},
    {"SidechainDucker stereo, ducked", 0.8f, perSample(0.8f, duckStereo)},
  };
  printf("%-46s %6s %10s %12s\n", "ducker (block 32)", "amp", "ns/sample", "TSC/sample");
  for(auto& r : rows)
    printf("%-46s %6.2f %10.3f %12.2f\n", r.name, r.amp, r.c.ns, r.c.cycles);

  SidechainDucker::destroy(mono);
  SidechainDucker::destroy(stereo);
  return 0;
}
