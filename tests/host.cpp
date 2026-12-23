// What a host provides the library, for the tests: the message.h functions, which report and fail, and the
// lookup tables of the fast maths, installed before main() as OwlProgram's system_tables.cpp does.
#include <cstdio>
#include <cstdlib>
#include "message.h"
#include "owlmath.h"
#include "FastLogTable.h"
#include "FastPowTable.h"

static struct Tables {
  Tables(){
    fast_log_set_table(fast_log_table, fast_log_table_size);
    fast_pow_set_table(fast_pow_table, fast_pow_table_size);
  }
} tables;

void debugMessage(const char* msg){ fprintf(stderr, "%s\n", msg); }
void debugMessage(const char* msg, int a){ fprintf(stderr, "%s %d\n", msg, a); }
void debugMessage(const char* msg, int a, int b){ fprintf(stderr, "%s %d %d\n", msg, a, b); }
void debugMessage(const char* msg, int a, int b, int c){ fprintf(stderr, "%s %d %d %d\n", msg, a, b, c); }
void debugMessage(const char* msg, float a){ fprintf(stderr, "%s %g\n", msg, a); }
void debugMessage(const char* msg, float a, float b){ fprintf(stderr, "%s %g %g\n", msg, a, b); }
void debugMessage(const char* msg, float a, float b, float c){ fprintf(stderr, "%s %g %g %g\n", msg, a, b, c); }

void error(int8_t code, const char* reason){
  fprintf(stderr, "error %d: %s\n", code, reason);
  exit(1);
}

void assert_failed(const char* msg, const char* location, int line){
  fprintf(stderr, "assertion failed: %s (%s:%d)\n", msg, location, line);
  exit(1);
}
