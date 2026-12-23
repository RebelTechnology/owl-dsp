// Compiled by `make header-tests` with -D_GLIBCXX_MATH_H (Makefile): checks that the flag leaves no isfinite in
// the global namespace, as in a build that takes its maths from <cmath> alone, so that the other header tests fail
// on an unqualified isfinite() call.
#include "owlmath.h"
#include <type_traits>

#ifdef __GLIBCXX__
struct StrictMathProbe {};
// chosen only when no better isfinite is in the global namespace
StrictMathProbe isfinite(...);
static_assert(std::is_same<decltype(isfinite(1.0f)), StrictMathProbe>::value,
              "<math.h> puts std::isfinite in the global namespace: header tests would not catch "
              "an unqualified isfinite()");
#endif
