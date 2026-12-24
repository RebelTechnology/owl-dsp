/*
 * Host micro-benchmark: KarplusStrongString (KarplusStrongString.h) at block size 32 and 128,
 * ringing at 55, 440 and 3520 Hz with the pick comb off and on, a pluck
 * (the noise burst) every block, a friction bow a sample at a time
 * (tick() and the same-sample reads) and a block at a time
 * (processBowed()), and an KarplusStrongStringBank of 6 and 12
 * sympathetic strings with an input; a note from rest on a 20 Hz string,
 * reset() or resetSpread() and its first block, and the blocks after a
 * resetSpread() until its lines hold nothing older; also the cost of setFrequency() (the
 * loop's design) and of four setters at once (one design, as they batch).
 * Prints ns and timestamp counter cycles (x86 only; the TSC runs at the nominal clock, not the boosted one) per string per sample.
 * Relative figures for one machine only, not a device's CPU.
 *
 * Built by `make bench` (BENCHFLAGS); build and run from the owl-dsp directory:
 *
 *   make bench && build/native/bench/KarplusStrongStringBench
 */
#include <stdio.h>
#include <stdlib.h>
#include <chrono>
#if defined(__x86_64__) || defined(__i386__)
#include <x86intrin.h>
#define HAVE_TSC 1
#endif
#include "KarplusStrongString.h"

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
  printf("%-22s %8.0f %6zu %14.2f %16.1f\n", what, f, block, c.ns, c.cycles);
}

int main(){
  const float freqs[] = {55, 440, 3520};
  const size_t blocks[] = {32, 128};
  const long samples = 4000000;
  printf("%-22s %8s %6s %14s %16s\n", "case", "Hz", "block", "ns/str/smp", "cycles/str/smp");
  for(size_t block : blocks){
    float in[128], out[128];
    for(size_t i = 0; i < block; ++i)
      in[i] = (float)((i * 7919) % 113) / 113.0f - 0.5f;
    for(float f : freqs){
      KarplusStrongString* s = KarplusStrongString::create(SR, 20);
      s->setFrequency(f);
      s->setDecay(4);
      s->setDecayStretch(0.3f);
      s->setBrightness(0.6f);
      s->setPickDirection(0.3f);
      s->pluck();
      long n = samples / block * block;
      print("ring", f, block, best(n, [&]{
        for(long i = 0; i < n; i += block){
          s->generate(out, block);
          sink = out[0];
        }
      }));
      s->setPickPosition(0.13f);
      print("ring, pick comb", f, block, best(n, [&]{
        for(long i = 0; i < n; i += block){
          s->process(in, out, block);
          sink = out[0];
        }
      }));
      print("pluck every block", f, block, best(n, [&]{
        for(long i = 0; i < n; i += block){
          s->pluck(0.9f);
          s->process(in, out, block);
          sink = out[0];
        }
      }));
      KarplusStrongString::destroy(s);
    }
    for(size_t count : {6, 12}){
      KarplusStrongStringBank* bank = KarplusStrongStringBank::create(SR, count, 20, 128);
      for(size_t k = 0; k < count; ++k){
        bank->getString(k)->setFrequency(82.4f * (1 + 0.25f * k));
        bank->getString(k)->setDecay(3);
      }
      bank->setCoupling(0.05f);
      long n = samples / count / block * block;
      char what[32];
      snprintf(what, sizeof(what), "bank of %zu", count);
      print(what, 0, block, best(n * count, [&]{
        for(long i = 0; i < n; i += block){
          bank->process(in, out, block);
          sink = out[0];
        }
      }));
      KarplusStrongStringBank::destroy(bank);
    }
  }
  // a friction bow a sample at a time through the same-sample reads
  for(size_t block : blocks){
    float out[128];
    for(float f : freqs){
      KarplusStrongString* s = KarplusStrongString::create(SR, 20);
      s->setFrequency(f);
      s->setDecay(4);
      s->setDecayStretch(0.3f);
      s->setBrightness(0.6f);
      s->setPickPosition(0.13f);
      long n = samples / block * block;
      print("friction bow, tick()", f, block, best(n, [&]{
        for(long i = 0; i < n; i += block){
          for(size_t k = 0; k < block; ++k){
            // a bowed-string patch's curve: vb 0.075, its width in proportion
            float dv = 0.075f - s->readBowVelocity();
            float q = 0.2f * fabsf(dv) * (1 / 0.075f) + 0.75f;
            q *= q;
            out[k] = s->tick(std::min(1 / (q * q), 1.0f) * dv);
          }
          sink = out[0];
        }
      }));
      print("friction bow, block", f, block, best(n, [&]{
        for(long i = 0; i < n; i += block){
          s->generateBowed([](float v){
            float dv = 0.075f - v;
            float q = 0.2f * fabsf(dv) * (1 / 0.075f) + 0.75f;
            q *= q;
            return std::min(1 / (q * q), 1.0f) * dv;
          }, out, block);
          sink = out[0];
        }
      }));
      KarplusStrongString::destroy(s);
    }
  }
  // a note from rest on a 20 Hz string (two 4096-float lines): reset() or
  // resetSpread(), then the note's first block, and the blocks after a
  // resetSpread() until the lines hold nothing older (the spread's cost)
  for(size_t block : blocks){
    float out[128];
    for(int spread : {0, 1}){
      KarplusStrongString* s = KarplusStrongString::create(SR, 20);
      s->setDecay(4);
      s->setPickPosition(0.13f);
      const long notes = 20000;
      Cost first = best(notes, [&, k = 0L]() mutable {
        for(long i = 0; i < notes; ++i){
          if(spread)
            s->resetSpread();
          else
            s->reset();
          s->setFrequency(55 + (k++ & 63));
          s->pluck(0.9f);
          s->generate(out, block);
          sink = out[0];
        }
      });
      printf("%-30s block %3zu: %10.1f ns, %8.0f cycles a note\n",
             spread ? "resetSpread() + first block" : "reset() + first block", block, first.ns, first.cycles);
      if(spread){
        // whole spreads: blocks until the lines are clean, every one counted
        long blocksRun = 0;
        Cost rest = best(1, [&]{
          blocksRun = 0;
          for(long i = 0; i < 200; ++i){
            s->resetSpread();
            s->pluck(0.9f);
            while(s->isSpreading()){
              s->generate(out, block);
              sink = out[0];
              ++blocksRun;
            }
          }
        });
        printf("%-30s block %3zu: %10.1f ns, %8.0f cycles a block (%ld blocks a note)\n",
               "spreading blocks", block, rest.ns / blocksRun, rest.cycles / blocksRun, blocksRun / 200);
      }
      KarplusStrongString::destroy(s);
    }
  }
  KarplusStrongString* s = KarplusStrongString::create(SR, 20);
  const long designs = 200000;
  // each design read back (getPeriod()), as a voice does before its block
  Cost c = best(designs, [&, k = 0L]() mutable {
    for(long i = 0; i < designs; ++i){
      s->setFrequency(100 + (k++ & 1023));
      sink = s->getPeriod();
    }
  });
  printf("setFrequency(): %.1f ns, %.0f cycles\n", c.ns, c.cycles);
  // frequency, decay, stretch and brightness moved together, as a held
  // note's knobs: one design since the setters batch
  c = best(designs, [&, k = 0L]() mutable {
    for(long i = 0; i < designs; ++i){
      float x = (float)(k++ & 1023) / 1024;
      s->setFrequency(100 + 100 * x);
      s->setDecay(2 + x);
      s->setDecayStretch(x);
      s->setBrightness(1 - x);
      sink = s->getPeriod();
    }
  });
  printf("four setters: %.1f ns, %.0f cycles\n", c.ns, c.cycles);
  KarplusStrongString::destroy(s);
  return 0;
}
