// Compiled on its own by `make header-tests`: RcEnvelope.h must include what it uses.
#include "RcEnvelope.h"

void rcEnvelopeHeaderTest(float* buffer, size_t len){
  RcEnvelope* env = RcEnvelope::create(48000);
  env->gate(true);
  env->process(FloatArray(buffer, len), FloatArray(buffer, len));
  RcEnvelope::destroy(env);
}
