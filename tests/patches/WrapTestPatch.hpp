#include "TestPatch.hpp"

class WrapTestPatch : public TestPatch {
public:
  // always in [0, size), and congruent to x: within rounding of x - size * k for an integer k
  void checkWrap(float x, float size){
    float w = wrapf(x, size);
    CHECK(w >= 0);
    CHECK(w < size);
    float k = roundf((x - w) / size);
    CHECK_CLOSE(x - k * size, w, fmaxf(fabsf(x), size) * 4e-7f);
  }
  WrapTestPatch(){
    {
      TEST("in range");
      CHECK_EQUAL(wrapf(0, 4), 0);
      CHECK_EQUAL(wrapf(1.5f, 4), 1.5f);
      CHECK_EQUAL(wrapf(nextafterf(4, 0), 4), nextafterf(4, 0));
    }
    {
      TEST("one size out: exact, as fmodf");
      for(int i = 0; i < 10000; ++i){
        float size = 1 + randf() * 1000;
        float x = opaque(randf() * size + size);
        CHECK_EQUAL(wrapf(x, size), fmodf(x, size));
        float y = -randf() * size;
        CHECK_EQUAL(wrapf(y, size), fmodf(y + size, size));
      }
      CHECK_EQUAL(wrapf(4, 4), 0);
      CHECK_EQUAL(wrapf(-4, 4), 0);
      CHECK_EQUAL(wrapf(2*M_PI + 0.25f, 2*M_PI), fmodf(2*M_PI + 0.25f, 2*M_PI));
    }
    {
      TEST("rounding at the edges");
      checkWrap(-1e-10f, 1); // x + size rounds up to size
      checkWrap(-1e-10f, 1048576);
      checkWrap(nextafterf(8, 0), 4); // x / size rounds up to 2
      checkWrap(-nextafterf(8, 0), 4);
    }
    {
      TEST("further out");
      for(int i = 0; i < 10000; ++i){
        float size = 1 + randf() * 1000;
        checkWrap((randf() - 0.5f) * size * 200, size);
      }
      checkWrap(1e6f, 2*M_PI);
      checkWrap(-1e6f, 2*M_PI);
    }
    {
      TEST("fabs_below");
      volatile float zero = 0; // not folded under -ffast-math
      const float nan = zero / zero, inf = 1 / zero;
      CHECK(fabs_below(0, 1));
      CHECK(fabs_below(-0.0f, 1));
      CHECK(fabs_below(0.5f, 1));
      CHECK(fabs_below(-0.5f, 1));
      CHECK(fabs_below(nextafterf(1, 0), 1));
      CHECK(!fabs_below(1, 1));
      CHECK(!fabs_below(-1, 1));
      CHECK(!fabs_below(2, 1));
      CHECK(fabs_below(1e30f, 3.4e38f));
      CHECK(!fabs_below(inf, 3.4e38f));
      CHECK(!fabs_below(-inf, 3.4e38f));
      CHECK(!fabs_below(nan, 3.4e38f));
      CHECK(!fabs_below(-nan, 3.4e38f));
    }
    {
      TEST("is_finite");
      volatile float zero = 0; // not folded under -ffast-math
      const float nan = zero / zero, inf = 1 / zero;
      CHECK(is_finite(0));
      CHECK(is_finite(-0.0f));
      CHECK(is_finite(1e-40f)); // denormal
      CHECK(is_finite(-1e-40f));
      CHECK(is_finite(1));
      CHECK(is_finite(FLT_MAX));
      CHECK(is_finite(-FLT_MAX));
      CHECK(!is_finite(inf));
      CHECK(!is_finite(-inf));
      CHECK(!is_finite(nan));
      CHECK(!is_finite(-nan));
    }
  }
};
