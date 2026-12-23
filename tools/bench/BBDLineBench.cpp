/*
 * Host micro-benchmark: BBDLine (BBDLine.h) at block size 32, 4096 stages
 * (a Memory Man-like line), at delays of 300, 100, 50 and 20 ms (clock 6.8,
 * 20.5, 41 and 102 kHz), filter orders 5 and 3; with a clock change every
 * block (a swept delay), and with compander and noise on; and the same with
 * the fixed c11 filters (order 3 in, 5 out), with a change of their scale
 * every block (Tone swept), the c11 compander reference and the c11
 * couplings. Prints the clock
 * events a sample, ns per sample and, on x86-64, TSC cycles per sample (the
 * TSC counts at its nominal rate, not the core clock, so treat the cycles as
 * a scaled ns figure). Relative figures for one machine only, not a device's
 * CPU. The best of many short runs, to ride out a busy host.
 *
 * Build with the device build's optimisation and run:
 *
 *   make bench && build/native/bench/BBDLineBench
 */
#include <stdio.h>
#include <stdlib.h>
#include <chrono>
#if defined(__x86_64__)
#include <x86intrin.h>
#endif
#include "BBDLine.h"

extern "C" void assert_failed(const char* msg, const char* location, int line){
  printf("assert failed: %s %s %d\n", msg, location, line);
  exit(1);
}

static const float SR = 48000;
static const size_t BLOCK = 32;
static const long SAMPLES = 48000L * 4;
static const int RUNS = 25;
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

// the best of RUNS runs of SAMPLES samples of noise through b; sweep: a
// new delay every block, within 1% of the given one; scale: a new fixed
// filter scale every block, 0.7 to 1
static Cost perSample(BBDLine* b, float delay, bool sweep, bool scale){
  static float in[BLOCK], out[BLOCK];
  uint32_t seed = 1;
  for(size_t i = 0; i < BLOCK; ++i){
    seed = seed * 1664525u + 1013904223u;
    in[i] = (int32_t)seed * (0.5f / 2147483648.0f);
  }
  FloatArray input(in, BLOCK), output(out, BLOCK);
  b->setDelay(delay);
  Cost best = {1e30, 1e30};
  for(int rep = 0; rep < RUNS; ++rep){
    auto start = std::chrono::steady_clock::now();
    uint64_t t0 = ticks();
    for(long i = 0, k = 0; i < SAMPLES; i += BLOCK, ++k){
      if(scale)
        b->setFixedFilterScale(0.7f + 0.3f * (k & 15) / 16.0f);
      if(sweep)
        b->setDelay(delay * (1.0f + 0.01f * (k & 15) / 16.0f));
      b->process(input, output);
      sink = out[0];
    }
    uint64_t t1 = ticks();
    std::chrono::duration<double, std::nano> dt = std::chrono::steady_clock::now() - start;
    best.ns = dt.count() / SAMPLES < best.ns ? dt.count() / SAMPLES : best.ns;
    best.cycles = (double)(t1 - t0) / SAMPLES < best.cycles ? (double)(t1 - t0) / SAMPLES : best.cycles;
  }
  return best;
}

int main(){
  BBDLine* o5 = BBDLine::create(SR, 4096, 5);
  BBDLine* o3 = BBDLine::create(SR, 4096, 3);
  BBDLine* full = BBDLine::create(SR, 4096, 5);
  full->setCompander(true);
  full->setNoise(0.001f);
  full->setLeak(2.0f);
  BBDLine* c11 = BBDLine::create(SR, 4096, 5);
  c11->setFixedFilters(true);
  BBDLine* c11full = BBDLine::create(SR, 4096, 5);
  c11full->setFixedFilters(true);
  c11full->setCompander(true);
  c11full->setCompanderReference(BBDLine::C11_COMPANDER_REF);
  c11full->setNoise(0.001f);
  c11full->setLeak(2.0f);
  BBDLine* c11coupled = BBDLine::create(SR, 4096, 5);
  c11coupled->setFixedFilters(true);
  c11coupled->setCompander(true);
  c11coupled->setCompanderReference(BBDLine::C11_COMPANDER_REF);
  c11coupled->setCouplings(true);
  c11coupled->setNoise(0.001f);
  c11coupled->setLeak(2.0f);
  const float delays[] = {0.3f, 0.1f, 0.05f, 0.02f};
  printf("%-40s %8s %8s %10s %12s\n", "BBDLine 4096 stages (block 32)", "delay ms", "ev/smp",
         "ns/sample", "TSC/sample");
  struct { const char* name; BBDLine* b; bool sweep, scale; } rows[] = {
    {"order 5, fixed clock", o5, false, false},
    {"order 5, clock change every block", o5, true, false},
    {"order 3, fixed clock", o3, false, false},
    {"order 5, compander, noise, leak", full, false, false},
    {"c11 fixed filters, fixed clock", c11, false, false},
    {"c11 fixed, clock change every block", c11, true, false},
    {"c11 fixed, scale change every block", c11, false, true},
    {"c11 fixed, clock and scale every block", c11, true, true},
    {"c11 fixed, c11 compander, noise, leak", c11full, false, false},
    {"the same with the c11 couplings", c11coupled, false, false},
  };
  for(auto& r : rows)
    for(float d : delays){
      Cost c = perSample(r.b, d, r.sweep, r.scale);
      printf("%-40s %8.0f %8.2f %10.3f %12.2f\n", r.name, d * 1000, 2 * r.b->getClock() / SR, c.ns,
             c.cycles);
    }
  BBDLine::destroy(o5);
  BBDLine::destroy(o3);
  BBDLine::destroy(full);
  BBDLine::destroy(c11);
  BBDLine::destroy(c11full);
  BBDLine::destroy(c11coupled);
  return 0;
}
