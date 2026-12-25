/*
 * Host micro-benchmark: WindBore (WindBore.h) at block size 32 and 128,
 * the reed, the jet and the stopped pipe (CLOSED_JET) blowing at 55, 440
 * and 1760 Hz: a steady breath
 * (setPressure()), a breath a sample at a time with breath noise, and a
 * glide (setFrequency() every block, the loop redesigned each time); also
 * the cost of one design (setFrequency() read back by getPeriod()).
 * Prints ns and timestamp counter cycles (x86 only; the TSC runs at the
 * nominal clock, not the boosted one) per bore per sample.
 * Relative figures for one machine only, not a device's CPU.
 *
 * Built by owl-dsp's `make bench` (build/native/bench/WindBoreBench), at
 * the device build's optimisation.
 */
#include <stdio.h>
#include <stdlib.h>
#include <chrono>
#if defined(__x86_64__) || defined(__i386__)
#include <x86intrin.h>
#define HAVE_TSC 1
#endif
#include "WindBore.h"

extern "C" void assert_failed(const char* msg, const char* location, int line){
  printf("assert failed: %s %s %d\n", msg, location, line);
  exit(1);
}

static const float SR = 48000;
static volatile float sink;

struct Cost {
  double ns, cycles;
};

template<class F>
static Cost best(long count, F f){
  Cost c = {1e30, 1e30};
  for(int rep = 0; rep < 5; ++rep){
    auto start = std::chrono::steady_clock::now();
#ifdef HAVE_TSC
    unsigned long long t0 = __rdtsc();
#endif
    f();
#ifdef HAVE_TSC
    double cy = (double)(__rdtsc() - t0) / count;
#else
    double cy = 0;
#endif
    std::chrono::duration<double, std::nano> dt = std::chrono::steady_clock::now() - start;
    if(dt.count() / count < c.ns){
      c.ns = dt.count() / count;
      c.cycles = cy;
    }
  }
  return c;
}

static void print(const char* what, float f, size_t block, Cost c){
  printf("%-26s %8.0f %6zu %14.2f %16.1f\n", what, f, block, c.ns, c.cycles);
}

int main(){
  const float freqs[] = {55, 440, 1760};
  const size_t blocks[] = {32, 128};
  const long samples = 4000000;
  printf("%-26s %8s %6s %14s %16s\n", "case", "Hz", "block", "ns/bore/smp", "cycles/bore/smp");
  for(WindBore::Excitation e : {WindBore::REED, WindBore::JET, WindBore::CLOSED_JET}){
    const bool reed = e == WindBore::REED;
    const char* name = reed ? "reed" : e == WindBore::JET ? "jet" : "stopped";
    char steady[32], breathing[32], glide[32];
    snprintf(steady, sizeof(steady), "%s, steady", name);
    snprintf(breathing, sizeof(breathing), "%s, breath and noise", name);
    snprintf(glide, sizeof(glide), "%s, glide", name);
    for(size_t block : blocks){
      float breath[128], out[128];
      for(size_t i = 0; i < block; ++i)
        breath[i] = 0.75f + 0.05f * (float)((i * 7919) % 113) / 113.0f;
      for(float f : freqs){
        WindBore* w = WindBore::create(SR, 20);
        w->setExcitation(e);
        w->setFrequency(f);
        w->setBrightness(reed ? 0.5f : 0.2f);
        w->setPressure(0.8f);
        long n = samples / block * block;
        print(steady, f, block, best(n, [&]{
          for(long i = 0; i < n; i += block){
            w->generate(out, block);
            sink = out[0];
          }
        }));
        w->setNoise(0.1f);
        print(breathing, f, block, best(n, [&]{
          for(long i = 0; i < n; i += block){
            w->process(breath, nullptr, out, block);
            sink = out[0];
          }
        }));
        print(glide, f, block, best(n, [&, k = 0L]() mutable {
          for(long i = 0; i < n; i += block){
            w->setFrequency(f * (1 + 0.06f * (float)(k++ & 63) / 64));
            w->generate(out, block);
            sink = out[0];
          }
        }));
        WindBore::destroy(w);
      }
    }
  }
  WindBore* w = WindBore::create(SR, 20);
  const long designs = 200000;
  Cost c = best(designs, [&, k = 0L]() mutable {
    for(long i = 0; i < designs; ++i){
      w->setFrequency(100 + (k++ & 1023));
      sink = w->getPeriod();
    }
  });
  printf("setFrequency(): %.1f ns, %.0f cycles\n", c.ns, c.cycles);
  WindBore::destroy(w);
  return 0;
}
