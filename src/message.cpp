/* debugMessage(), error() and assert_failed(): the text is formatted here, in one buffer, and shown through the
 * host's owl_message() and owl_error() (owlhost.h). */
#include "message.h"
#include "owlhost.h"

static char buffer[64];

/* not inlined into their callers: formatting a message is never worth the code at every call site */
#define MESSAGE_FUNCTION __attribute__((noinline))
static const char hexnumerals[] = "0123456789abcdef";

char* msg_itoa(int val, int base){
  static char buf[34] = {0}; // 32 binary digits, a sign and the terminator
  int i = 32;
  unsigned int part = val < 0 ? 0u - (unsigned int)val : (unsigned int)val;
  do{
    buf[i--] = hexnumerals[part % base];
    part /= base;
  }while(part && i);
  if(val < 0)
    buf[i--] = '-';
  return &buf[i+1];
}

char* msg_ftoa(float val, int base){
  static char buf[16] = {0};
  int i = 14;
  // print 2 decimal points
  int frac = (int)((val-int(val))*100);
  unsigned int part = frac < 0 ? -frac : frac;
  do{
    buf[i--] = hexnumerals[part % base];
    part /= base;
  }while(i > 12);
  buf[i--] = '.';
  int whole = int(val);
  part = whole < 0 ? 0u - (unsigned int)whole : (unsigned int)whole;
  do{
    buf[i--] = hexnumerals[part % base];
    part /= base;
  }while(part && i);
  if(val < 0.0f)
    buf[i--] = '-';
  return &buf[i+1];
}

/* append at most max characters of s at p, never past the end of buffer */
static char* append(char* p, const char* s, size_t max = sizeof(buffer)){
  char* end = buffer + sizeof(buffer) - 1;
  while(*s && max-- && p < end)
    *p++ = *s++;
  *p = '\0';
  return p;
}

static char* append(char* p, int a){
  return append(append(p, " "), msg_itoa(a, 10));
}

static char* append(char* p, float a){
  return append(append(p, " "), msg_ftoa(a, 10));
}

MESSAGE_FUNCTION void debugMessage(const char* msg){
  append(buffer, msg);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, int a){
  append(append(buffer, msg, 48), a);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, int a, int b){
  append(append(append(buffer, msg, 32), a), b);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, int a, int b, int c){
  append(append(append(append(buffer, msg, 32), a), b), c);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, float a){
  append(append(buffer, msg, 48), a);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, float a, float b){
  append(append(append(buffer, msg, 32), a), b);
  owl_message(buffer);
}

MESSAGE_FUNCTION void debugMessage(const char* msg, float a, float b, float c){
  append(append(append(append(buffer, msg, 32), a), b), c);
  owl_message(buffer);
}

MESSAGE_FUNCTION void error(int8_t code, const char* reason){
  owl_error(code, reason);
}

MESSAGE_FUNCTION void assert_failed(const char* msg, const char* location, int line){
  char* p = append(buffer, msg, 32);
  p = append(p, " in ");
  p = append(p, location, 32);
  p = append(p, " line ");
  append(p, msg_itoa(line, 10));
  owl_error(PROGRAM_ERROR_STATUS, buffer);
}
