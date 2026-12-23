/*
 * Host micro-benchmark: Drift (pitch ratios, pitch and cutoff ratios, and
 * once per block), block-based at block size 32. Prints ns/sample and, from the clock given as the first argument
 * in GHz (default 3), host cycles/sample, for relative comparison on one
 * machine only, not a device's CPU.
 *
 * Build with the device build's optimisation and run:
 *
 *   make bench && build/native/bench/DriftBench 3.0
 */
#include <stdio.h>
#include <stdlib.h>
#include <chrono>
#include "Drift.h"

static const float SR = 48000;
static const int BLOCK = 32;
static const long SAMPLES = 48000L * 200;

static volatile float sink;

template<class F>
static double nsPerSample(F f){
  double best = 1e30;
  for(int rep = 0; rep < 5; ++rep){
    auto start = std::chrono::steady_clock::now();
    for(long i = 0; i < SAMPLES; i += BLOCK)
      f();
    std::chrono::duration<double, std::nano> dt = std::chrono::steady_clock::now() - start;
    best = dt.count() / SAMPLES < best ? dt.count() / SAMPLES : best;
  }
  return best;
}

int main(int argc, char** argv){
  const double ghz = argc > 1 ? atof(argv[1]) : 3.0;
  float buf[BLOCK], buf2[BLOCK];
  FloatArray out(buf, BLOCK), out2(buf2, BLOCK);

  Drift pitch(SR, 1), both(SR, 2), block(SR, 3);
  Drift* all[] = {&pitch, &both, &block};
  for(Drift* d : all){
    d->setRate(1);
    d->setDetune(10);
    d->setCutoffSlop(100);
  }
  struct { const char* name; double ns; } rows[] = {
    {"Drift pitch", nsPerSample([&]{ pitch.generate(out); sink = buf[0]; })},
    {"Drift pitch + cutoff", nsPerSample([&]{ both.generate(out, out2); sink = buf[0] + buf2[0]; })},
    {"Drift per block", nsPerSample([&]{ sink = block.getPitchRatio() + block.getCutoffRatio(); block.advance(BLOCK); })},
  };
  printf("%-28s %10s %14s\n", "block", "ns/sample", "cycles/sample");
  for(auto& r : rows)
    printf("%-28s %10.3f %14.2f\n", r.name, r.ns, r.ns * ghz);
  return 0;
}
