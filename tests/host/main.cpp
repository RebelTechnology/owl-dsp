/* Runs one test patch (TEST_PATCH, the header, and TEST_CLASS) on the host: its checks run in its constructor, then
 * one block of processAudio(). Exits 0 if every check passed. Provides what a host provides owl-dsp: the owlhost.h
 * functions and the fast maths tables. */
#include <stdio.h>
#include <stdlib.h>
#include "FastPowTable.h"
#include "FastLogTable.h"
#include TEST_PATCH

/* the host functions (owlhost.h): print, and stop at an error unless a test expects one (OWL_TEST_HOST) */
const char* hostMessage = NULL;
int8_t hostError = 0;
bool hostTrapErrors = false;
extern "C" {
  void owl_message(const char* message){
    hostMessage = message;
    printf("%s\n", message);
  }
  void owl_error(int8_t code, const char* message){
    hostMessage = message;
    hostError = code;
    if(hostTrapErrors)
      return;
    printf("Error %d: %s\n", code, message);
    exit(-1);
  }
}

#define STR(x) #x
#define NAME(x) STR(x)

int main(){
  fast_log_set_table(fast_log_table, fast_log_table_size);
  fast_pow_set_table(fast_pow_table, fast_pow_table_size);
  TestPatch* patch = new TEST_CLASS();
  AudioBuffer* buffer = AudioBuffer::create(2, TestPatch::BLOCK_SIZE);
  patch->processAudio(*buffer);
  AudioBuffer::destroy(buffer);
  bool ok = patch->success;
  printf("%s: %d passed, %d failed\n", NAME(TEST_CLASS), patch->passed, patch->failed);
  delete patch;
  return ok ? 0 : 1;
}
