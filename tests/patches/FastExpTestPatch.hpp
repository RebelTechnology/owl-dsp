#include "TestPatch.hpp"

#ifdef expf
#undef expf
#endif
#include <math.h>

class FastExpTestPatch : public TestPatch {
public:
  FastExpTestPatch(){
    {
      TEST("FastExp");
      float maxPerc = 0;
#ifdef ARM_CORTEX
      float threshold = 0.02;
#else
      float threshold = 0.544; // maximum relative error accepted: 0.02 for big tables, 0.544 for small
#endif      
      int errs = 0;
      int tests = 0;
      for(int n = -90; n < 90; n++){
        float x = randf() * n;
        float approx = fast_expf(x);
        float exact = expf(x);
        float err = fabsf(approx - exact);
        float perc = (exact == 0.00 || std::isfinite(exact)) == 0 ? err*100 : (err/exact)*100;
	CHECK(perc<threshold);
        maxPerc = maxPerc > perc ? maxPerc : perc;
        if(fabsf(perc) > threshold)
	  errs++;
	tests++;
      }
      debugMessage("threshold / errors %:", threshold, 100.0f*errs/tests);
      debugMessage("max error %:", maxPerc);
    }
    {
      TEST("FastExp at the ends of its range");
      // correct while the result is a normal float: x log2(e) within -126 to 128 (owlmath.h). As ratios: under
      // -ffast-math a denormal (1% of the smallest results) can be flushed to 0
      const float xs[] = {-87.3f, -87.0f, -80.0f, 80.0f, 88.0f, 88.7f};
      for(float x : xs){
        float y = fast_expf(opaque(x));
        CHECK(is_finite(y) && fabsf(y / expf(x) - 1) < 0.01f);
      }
      CHECK(fabsf(fast_powf(2.0f, opaque(-125.5f)) / exp2f(-125.5f) - 1) < 0.01f);
      CHECK(fabsf(fast_powf(2.0f, opaque(127.5f)) / exp2f(127.5f) - 1) < 0.01f);
    }
  }
};

