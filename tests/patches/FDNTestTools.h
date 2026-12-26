#ifndef __FDNTestTools_h__
#define __FDNTestTools_h__

#include "FDN.h"

/** What the FDN test patches share */
struct FDNTestTools {
  static constexpr float SR = 48000;
  static constexpr size_t BANDS = T60Filter::BANDS;


  struct Rng {
    uint32_t s;
    explicit Rng(uint32_t seed): s(seed) {}
    float uniform(float lo, float hi){
      s ^= s << 13;
      s ^= s >> 17;
      s ^= s << 5;
      return lo + (hi - lo) * (float)(s >> 8) / 16777216.0f;
    }
  };

  // energy in the lines: the last m_i samples of line i, the ones still to be read
  // lines first .. first + count - 1 only, with count > 0
  template<size_t N, class A, size_t G, bool M>
  static double stored(FDN<N, A, G, M>* f, size_t first = 0, size_t count = 0){
    double e = 0;
    for(size_t i = first; i < (count ? first + count : N); ++i){
      DelayLine<NO_INTERPOLATION>* d = f->getDelayLine(i);
      const float* p = d->getData();
      size_t mask = d->getSize() - 1, w = d->getWriteIndex();
      for(int j = 1; j <= f->getDelay(i); ++j){
        double x = p[(w - j) & mask];
        e += x * x;
      }
    }
    return e;
  }

  // len samples in blocks of 32: a unit impulse first if kick, else silence
  template<size_t N, class A, size_t G, bool M>
  static void impulse(FDN<N, A, G, M>* f, size_t len, float* out = NULL, bool kick = true){
    float x[32], y[32];
    for(size_t n = 0; n < len; n += 32){
      memset(x, 0, sizeof(x));
      if(n == 0 && kick)
        x[0] = 1;
      f->process(x, y, 32);
      if(out)
        memcpy(out + n, y, 32 * sizeof(float));
    }
  }

  // the default delays times scale, rounded
  template<size_t N>
  static void scaled(float scale, int* d){
    for(size_t i = 0; i < N; ++i)
      d[i] = (int)(FDN<N>::getDefaultDelays()[i] * scale + 0.5f);
  }

  static bool sameDesign(const ThreeBandT60Filter* a, const ThreeBandT60Filter* b){
    return memcmp(a->getCoefficients(), b->getCoefficients(), 6 * sizeof(float)) == 0;
  }

  // the energy the loop returns at a band: mean of g^2 / (1 - g^2) over the lines
  template<size_t N, class A>
  static double energy(FDN<N, A>* f, float t60){
    double e = 0;
    for(size_t i = 0; i < N; ++i){
      double g2 = pow(10, -6.0 * f->getDelay(i) / (SR * t60));
      e += g2 / (1 - g2);
    }
    return e / N;
  }

  // a random orthogonal matrix, row-major: Givens rotations of every pair, in double
  template<size_t M>
  static void randomOrthogonal(float* m, uint32_t seed){
    double q[M * M];
    for(size_t i = 0; i < M * M; ++i)
      q[i] = i % (M + 1) == 0 ? 1 : 0;
    Rng rng(seed);
    for(int sweep = 0; sweep < 3; ++sweep)
      for(size_t a = 0; a < M; ++a)
        for(size_t b = a + 1; b < M; ++b){
          const double t = rng.uniform(-M_PI, M_PI), c = cos(t), s = sin(t);
          for(size_t j = 0; j < M; ++j){
            const double u = q[a * M + j], v = q[b * M + j];
            q[a * M + j] = c * u - s * v;
            q[b * M + j] = s * u + c * v;
          }
        }
    for(size_t i = 0; i < M * M; ++i)
      m[i] = (float)q[i];
  }

  // the same target design in every filter, to the bit: each line filter and
  // corrector's magnitude at every band centre, and the make-up gain
  template<size_t N, class A, size_t G, bool M>
  static bool sameDesign(FDN<N, A, G, M>* a, FDN<N, A, G, M>* b){
    bool same = a->getCorrectorGain() == b->getCorrectorGain();
    for(size_t k = 0; k < BANDS; ++k){
      const float hz = T60Filter::getBandFrequency(k);
      for(size_t i = 0; i < N; ++i)
        same = same && a->getFilter(i)->getMagnitude(hz) == b->getFilter(i)->getMagnitude(hz);
      for(size_t c = 0; c < 2; ++c)
        same = same && a->getCorrector(c)->getMagnitude(hz) == b->getCorrector(c)->getMagnitude(hz);
    }
    return same;
  }

  /*
   * Hot input: secs of noise at +-level into f, then rest seconds of silence, stereo in blocks of 64; true if every
   * sample is finite and below limit (fabs_below(): it tests the bits, so NaN and inf fail under -ffast-math too)
   */
  template<class F>
  static bool hotRun(F* f, float level, float secs, float rest, float limit, uint32_t seed = 1){
    return run(f, level, secs, rest, seed, [limit](float y){ return fabs_below(y, limit); });
  }
  /* as hotRun(), true if every sample is finite (is_finite()) */
  template<class F>
  static bool finiteRun(F* f, float level, float secs, float rest, uint32_t seed = 1){
    return run(f, level, secs, rest, seed, [](float y){ return is_finite(y) != 0; });
  }
  template<class F, class P>
  static bool run(F* f, float level, float secs, float rest, uint32_t seed, P ok1){
    Rng rng(seed);
    float x[64], l[64], r[64];
    const size_t n = (size_t)(secs * SR), m = (size_t)((secs + rest) * SR);
    bool ok = true;
    for(size_t done = 0; done < m && ok; done += 64){
      for(size_t i = 0; i < 64; ++i)
        x[i] = done < n ? rng.uniform(-level, level) : 0.0f;
      f->process(x, l, r, 64);
      for(size_t i = 0; i < 64; ++i)
        ok = ok && ok1(l[i]) && ok1(r[i]);
    }
    return ok;
  }

  /*
   * The bound of a hot run of 0.5 s at +-1e6: a lossless (frozen) loop sums the input's energy, so the lines peak
   * near 1e6 sqrt(24000), about 2e8, and the tone corrector's make-up adds at most 60 dB: 1e12 leaves room. A loop
   * that grew would pass it within a second.
   */
  static constexpr float HOT_LEVEL = 1e6f;
  static constexpr float HOT_LIMIT = 1e12f;

  // extreme finite parameters: huge, zero, tiny, negative
  static constexpr float EXTREMES[] = {1e30f, -1e30f, 0.0f, 1e-30f, -1e-30f};

};

#endif // __FDNTestTools_h__
