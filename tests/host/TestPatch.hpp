#ifndef __TestPatch_hpp__
#define __TestPatch_hpp__

/* owl-dsp's test harness: the checks of OwlProgram's TestPatches/TestPatch.hpp, without its Patch base. The test
 * patches in tests/patches/ build with either: here with `make test`, in OwlProgram with `make tests` and, on a
 * device, `make TEST=<name> owl2`. A test patch runs its checks in its constructor. */

#include <float.h>
#include "owlmath.h"
#include "message.h"
#include "FloatArray.h"
#include "AudioBuffer.h"
#include "PatchParameterId.h"

/* main.cpp's host functions keep the last message and error; with hostTrapErrors an error doesn't exit */
#define OWL_TEST_HOST
extern const char* hostMessage;
extern int8_t hostError;
extern bool hostTrapErrors;

/* the names a test patch has from OwlProgram's basicmaths.h */
using std::min;
using std::max;
using std::abs;
using std::clamp;

#define TEST(name) do{ errormessage = (char*)("Test " name " failed line"); }while(0)
#define CHECK(cond) if(!(cond)){ fail("CHECK(" #cond ") fail", __LINE__); }else{ pass(); }
#define CHECK_RELATIVE(a, b, c) if(abs(((a)-(b))/(a))>(c)){ fail("CHECK_RELATIVE(" #a ", " #b ", " #c ") fail", __LINE__); }else{ pass(); }
#define REQUIRE(cond) if(!(cond)){ assert_failed("REQUIRE(" #cond ") fail", "", __LINE__); }else{ pass(); }
#define CHECK_EQUAL(a, b) check_equal(a, b, "CHECK_EQUAL(" #a ", " #b ") fail", __LINE__)
#define CHECK_CLOSE(a, b, c) check_close(a, b, c, "CHECK_CLOSE(" #a ", " #b ", " #c ") fail", __LINE__)

class TestPatch {
public:
  static constexpr float SAMPLE_RATE = 48000;
  static constexpr int BLOCK_SIZE = 64;
  const float DEFAULT_TOLERANCE = 2*FLT_EPSILON;
  const char* DEFAULT_MESSAGE = (char*)"Tests passed/failed";
  bool success;
  int passed;
  int failed;
  char* errormessage;
  void pass(){
    passed++;
  }
  void fail(const char* condition, int line){
    debugMessage(condition);
    debugMessage(errormessage, line);
    success = false;
    failed++;
  }
  bool check_equal(float a, float b, const char* msg, int line){
    if(a != b){
      debugMessage("CHECK_EQUAL", a, b);
      fail(msg, line);
      return false;
    }
    pass();
    return true;
  }
  bool check_close(float a, float b, float c, const char* msg, int line){
    if(abs((a)-(b))>(c)){
      debugMessage("CHECK_CLOSE", a, b, c);
      fail(msg, line);
      return false;
    }
    pass();
    return true;
  }
  /* Under -ffast-math the compiler may contract, reassociate or vectorise two paths to one result each its own way:
   * there a and b within tol also pass a bit-exact compare. False in the normal build */
  static bool fastMathClose(float a, float b, float tol){
#ifdef __FAST_MATH__
    return fabsf(a - b) <= tol;
#else
    return false;
#endif
  }
  /* n samples of a and b the same bit for bit; under -ffast-math, also within tol times a's peak, with the worst
   * difference in a message: two paths to one signal (a block length, a vectorised loop and its remainder) may
   * round their own way there */
  static bool sameSamples(const float* a, const float* b, size_t n, float tol){
    if(__builtin_memcmp(a, b, n * sizeof(float)) == 0)
      return true;
#ifdef __FAST_MATH__
    float peak = 0, worst = 0;
    for(size_t i = 0; i < n; ++i){
      peak = std::max(peak, fabsf(a[i]));
      worst = std::max(worst, fabsf(a[i] - b[i]));
    }
    debugMessage("fast-math: worst difference re the peak, ppm", worst / peak * 1e6f);
    return worst <= tol * peak;
#else
    (void)tol;
    return false;
#endif
  }
  /* x, rounded to a float the compiler can't see through: under -ffast-math it may fold an input's rounding into
   * the expression that uses it, where a reference (fmodf, double) gets the rounded input */
  static float opaque(float x){
    volatile float v = x;
    return v;
  }
  /* NaN and inf the compiler can't see as constants, which -ffast-math may fold, and the checks on them with it */
  static float notANumber(){
    volatile float x = NAN;
    return x;
  }
  static float infinity(){
    volatile float x = INFINITY;
    return x;
  }
  /* false for NaN and inf: under -ffast-math isfinite() folds to true, where fabs_below() tests the bits */
  static bool finiteSample(float x){
    return fabs_below(x, FLT_MAX);
  }
  /* +inf or -inf: under -ffast-math isinf() folds to false, and clang folds a test for inf's bits too, unless they
   * pass through a volatile */
  static bool infiniteSample(float x){
    uint32_t t;
    __builtin_memcpy(&t, &x, sizeof(t));
    volatile uint32_t a = t;
    return (a & 0x7fffffffu) == 0x7f800000u;
  }
  TestPatch(): success(true), passed(0), failed(0), errormessage((char*)DEFAULT_MESSAGE){}
  virtual ~TestPatch(){}
  /* what OwlProgram's harness gives a test patch: its sample rate and block size */
  float getSampleRate(){ return SAMPLE_RATE; }
  int getBlockSize(){ return BLOCK_SIZE; }
  virtual void processAudio(AudioBuffer& buffer){}
};

#endif // __TestPatch_hpp__
