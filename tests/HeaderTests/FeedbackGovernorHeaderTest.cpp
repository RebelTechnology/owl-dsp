// Compiled on its own by `make header-tests`: FeedbackGovernor.h must include what it uses.
#include "FeedbackGovernor.h"

void feedbackGovernorHeaderTest(const float* input, float* buffer, size_t len){
  FeedbackGovernor* governor = FeedbackGovernor::create(48000);
  governor->process(input, buffer, len);
  FeedbackGovernor::destroy(governor);
}
