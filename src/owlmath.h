#ifndef __owlmath_h__
#define __owlmath_h__

/* OWL's fast maths: the fast functions, and on Cortex-M the C library's float maths functions in their place.
 *
 * On Cortex-M, owlmath.c defines the C library's sinf, cosf, sincosf, expf, exp2f, exp10f, powf, logf, log2f, log10f
 * and rand / srand with the fast versions, linked ahead of the C library (owl-dsp.mk, OWLMATH=yes, the default),
 * so every call to them resolves there. This header also gives them inline definitions, so that a call compiled with
 * it inlines (GNU inline semantics: no out-of-line copy is emitted here; a call that is not inlined goes to
 * owlmath.c's). The double-precision functions are the C library's: OwlProgram's basicmaths.h maps their names to the
 * fast float versions with macros, for the patches; the library calls the float functions. */

#include "owldefs.h"
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#ifdef __cplusplus
#include <cmath>
#include <algorithm>
#endif
#ifdef ARM_CORTEX
#include "arm_math.h" /* CMSIS-DSP, the array maths and FFTs on Cortex-M */
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifdef __cplusplus
extern "C" {
#endif

  float arm_sqrtf(float in);
  void arm_srand32(uint32_t s);
  uint32_t arm_rand32();

  /*
   * Fast lookup-based exponentials: 2^v with v = y log2(x) for fast_powf(x, y), x log2(e) for fast_expf(x), x for
   * fast_exp2f(x) and x log2(10) for fast_exp10f(x). Correct, to the table's precision, while the result is a normal
   * float: v within -126 to 128 (fast_expf: x within about -87.3 to 88.7). Nothing clamps v: outside that the result
   * is wrong. From -127 to -126 it is a wrong tiny value; below -127 a negative number, -inf or NaN; from 128 inf
   * or NaN; and from v = 129, or below -383, the conversion to the float's bits overflows. On the devices expf(),
   * exp2f(), exp10f() and powf() are these: keep their arguments in range.
   */
  float fast_powf(float x, float y);
  float fast_expf(float x);
  float fast_exp2f(float x);
  float fast_exp10f(float x);
  void fast_pow_set_table(const uint32_t* table, int size);

  // fast lookup-based logarithmics
  float fast_logf(float x);
  float fast_log2f(float x);
  float fast_log10f(float x);
  uint32_t fast_log2i(uint32_t x);
  void fast_log_set_table(const float* table, int size);

  // fast approximations
  float fast_atan2f(float a, float b);

  /** generate a random number in the range [0, 1) */
  float randf();

  float fast_fmodf(float x, float y);

  /** wrapf() further out of range: x - size * floor(x / size), rounded back into [0, size) */
  float wrapf_far(float x, float size) __attribute__((noinline, cold));

  /** x wrapped into [0, size), for size > 0, without the C library's fmodf. Less than one size out of range (the usual
   * case for a phase or a buffer index) it is one add or subtract, inline, and the same as fmodf(x, size) above the
   * range and fmodf(x + size, size) below it; further out, wrapf_far() */
  static inline float wrapf(float x, float size){
    if(x >= size){
      x -= size;
      if(x < size)
        return x;
    }else if(x < 0){
      x += size;
      if(x >= 0 && x < size) // a tiny negative x rounds x + size up to size
        return x;
    }else{
      return x;
    }
    return wrapf_far(x, size);
  }

  /** |x| < limit, for a finite limit > 0, and false for inf and NaN. It compares the bits as integers, so it holds
   * under -ffast-math, where isfinite() folds to true and a float compare can take NaN as below anything */
  static OWL_INLINE int fabs_below(float x, float limit){
    uint32_t a, b;
    __builtin_memcpy(&a, &x, sizeof(a));
    __builtin_memcpy(&b, &limit, sizeof(b));
    return (a & 0x7fffffffu) < b;
  }

  /** x is neither NaN nor inf. It tests the bits as integers (the exponent not all ones), so it holds under
   * -ffast-math, where isfinite() folds to true */
  static OWL_INLINE int is_finite(float x){
    uint32_t a;
    __builtin_memcpy(&a, &x, sizeof(a));
    return (a << 1) < 0xff000000u;
  }

#if defined(ARM_CORTEX) && !defined(exp10f)
  /* GNU extensions newlib declares only with _GNU_SOURCE */
  float exp10f(float x);
  double exp10(double x);
#endif

#if defined(ARM_CORTEX) && !defined(OWLMATH_IMPLEMENTATION) && !defined(OWL_EXACT_MATH)
  float arm_sin_f32(float x);
  float arm_cos_f32(float x);
#define OWLMATH_INLINE extern inline __attribute__((gnu_inline, always_inline))
  OWLMATH_INLINE float sinf(float x){ return arm_sin_f32(x); }
  OWLMATH_INLINE float cosf(float x){ return arm_cos_f32(x); }
  OWLMATH_INLINE float expf(float x){ return fast_expf(x); }
  OWLMATH_INLINE float exp2f(float x){ return fast_exp2f(x); }
  OWLMATH_INLINE float exp10f(float x){ return fast_exp10f(x); }
  OWLMATH_INLINE float powf(float x, float y){ return fast_powf(x, y); }
  OWLMATH_INLINE float logf(float x){ return fast_logf(x); }
  OWLMATH_INLINE float log2f(float x){ return fast_log2f(x); }
  OWLMATH_INLINE float log10f(float x){ return fast_log10f(x); }
  OWLMATH_INLINE int rand(void){ return (int)(arm_rand32() >> 1); } /* 0 .. RAND_MAX */
#endif

#ifdef __cplusplus
}
#endif

#if defined(__APPLE__) && !defined(exp10f)
/* macOS libm provides exp10 and exp10f only as __exp10 and __exp10f */
static inline float exp10f(float x){ return __exp10f(x); }
#endif

#endif /* __owlmath_h__ */
