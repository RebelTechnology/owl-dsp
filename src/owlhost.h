#ifndef __owlhost_h__
#define __owlhost_h__

/* What a host provides owl-dsp: the library calls these, and every host (the OWL's OwlProgram, a test runner, any
 * other platform) defines them. There are no defaults: a host that leaves one out fails to link.
 *
 * The host also sets the fast maths tables at start-up, before any patch code runs (fast_pow_set_table() and
 * fast_log_set_table() in owlmath.h), and provides operator new and delete, malloc and free, and the C maths library. */

#include <stdint.h>
#include <stddef.h>
#ifdef ARM_CORTEX
#include "arm_math.h"
#endif

#ifdef __cplusplus
extern "C" {
#endif

  /** Show a message (debugMessage()). The host may keep the pointer, not a copy: the text stays valid until the next
   * call to owl_message() or owl_error() */
  void owl_message(const char* message);

  /** Report an error, with one of the error codes in message.h (error(), a failed ASSERT): the host stops the patch or
   * the program. The text is kept as for owl_message() */
  void owl_error(int8_t code, const char* message);

#ifdef ARM_CORTEX
  /** Initialise CMSIS-DSP FFT instances, whose tables the host may hold (on the OWL, the firmware does it with a
   * service call): len is 32, 64, 128, 256, 512, 1024, 2048 or 4096. Return 0, or non-zero on failure */
  int owl_rfft_fast_init_f32(arm_rfft_fast_instance_f32* instance, size_t len);
  int owl_cfft_init_f32(arm_cfft_instance_f32* instance, size_t len);
#endif

#ifdef __cplusplus
}
#endif

#endif /* __owlhost_h__ */
