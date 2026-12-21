/* Runs one test patch (TEST_PATCH, the header, and TEST_CLASS) on the host: its checks run in its constructor, then
 * one block of processAudio(). Exits 0 if every check passed. Provides what a host provides owl-dsp: the message.h
 * functions and the fast maths tables. */
#include <stdio.h>
#include <stdlib.h>
#include "FastPowTable.h"
#include "FastLogTable.h"
#include TEST_PATCH

extern "C" {
  void debugMessage(const char* msg){ printf("%s\n", msg); }
  void error(int8_t code, const char* reason){
    printf("Error %d: %s\n", code, reason);
    exit(-1);
  }
  void assert_failed(const char* msg, const char* location, int line){
    printf("Assertion failed: %s, in %s line %d\n", msg, location, line);
    exit(-1);
  }
  char* msg_itoa(int val, int base){
    static char buf[34];
    snprintf(buf, sizeof(buf), base == 16 ? "%x" : "%d", val);
    return buf;
  }
  char* msg_ftoa(float val, int base){
    static char buf[32];
    snprintf(buf, sizeof(buf), "%.2f", val);
    return buf;
  }
}
void debugMessage(const char* msg, int a){ printf("%s %d\n", msg, a); }
void debugMessage(const char* msg, int a, int b){ printf("%s %d %d\n", msg, a, b); }
void debugMessage(const char* msg, int a, int b, int c){ printf("%s %d %d %d\n", msg, a, b, c); }
void debugMessage(const char* msg, float a){ printf("%s %f\n", msg, a); }
void debugMessage(const char* msg, float a, float b){ printf("%s %f %f\n", msg, a, b); }
void debugMessage(const char* msg, float a, float b, float c){ printf("%s %f %f %f\n", msg, a, b, c); }
void assert_failed(uint8_t* location, uint32_t line){
  printf("Assertion failed: %s line %u\n", (const char*)location, (unsigned)line);
  exit(-1);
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
