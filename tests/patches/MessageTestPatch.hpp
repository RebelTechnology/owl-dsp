#include "TestPatch.hpp"
#include <string.h>

/*
 * Unit test for message.cpp: debugMessage(), error() and assert_failed() format into one 64-byte buffer and hand it
 * to the host (owlhost.h). Needs owl-dsp's test host, which keeps the last message: elsewhere it checks nothing.
 */
class MessageTestPatch : public TestPatch {
public:
#ifdef OWL_TEST_HOST
  void checkMessage(const char* expected){
    REQUIRE(hostMessage != NULL);
    if(strcmp(hostMessage, expected) != 0)
      debugMessage(expected); // shows what was expected, after the failed check's message
    CHECK(strcmp(hostMessage, expected) == 0);
  }
  MessageTestPatch(){
    {
      TEST("debugMessage");
      debugMessage("hello");
      checkMessage("hello");
      debugMessage("int", 42);
      checkMessage("int 42");
      debugMessage("ints", -7, 0, 2147483647);
      checkMessage("ints -7 0 2147483647");
      debugMessage("min", (int)0x80000000);
      checkMessage("min -2147483648");
      debugMessage("float", 1.25f);
      checkMessage("float 1.25");
      debugMessage("floats", -0.5f, 3.0f, -12.75f);
      checkMessage("floats -0.50 3.00 -12.75");
    }
    {
      TEST("msg_itoa");
      CHECK(strcmp(msg_itoa(255, 16), "ff") == 0);
      CHECK(strcmp(msg_itoa(5, 2), "101") == 0);
      CHECK(strcmp(msg_itoa(-1, 2), "-1") == 0);
    }
    const char* longText = "0123456789012345678901234567890123456789012345678901234567890123456789";
    {
      TEST("long messages stay in the buffer");
      debugMessage(longText);
      CHECK_EQUAL((int)strlen(hostMessage), 63);
      debugMessage(longText, -2147483647 - 1, -2147483647 - 1, -2147483647 - 1); // 32 + 3 * 12
      CHECK_EQUAL((int)strlen(hostMessage), 63);
      CHECK(strncmp(hostMessage, longText, 32) == 0);
      debugMessage(longText, -1234567.5f, -1234567.5f, -1234567.5f); // 32 + 3 * 12
      CHECK_EQUAL((int)strlen(hostMessage), 63);
    }
    {
      TEST("error and assert_failed");
      hostTrapErrors = true;
      error(OUT_OF_MEMORY_ERROR_STATUS, "Out of memory");
      CHECK_EQUAL(hostError, OUT_OF_MEMORY_ERROR_STATUS);
      CHECK(strcmp(hostMessage, "Out of memory") == 0);
      assert_failed("Bad size", "void Thing::init(int)", 12);
      CHECK_EQUAL(hostError, PROGRAM_ERROR_STATUS);
      checkMessage("Bad size in void Thing::init(int) line 12");
      assert_failed(longText, longText, 1234567); // 32 + 4 + 32 + 6 + 7
      CHECK_EQUAL((int)strlen(hostMessage), 63);
      hostTrapErrors = false;
    }
  }
#else
  MessageTestPatch(){}
#endif
};
