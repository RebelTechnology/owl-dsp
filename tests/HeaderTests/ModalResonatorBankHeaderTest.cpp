// Compiled on its own by `make header-tests`: ModalResonatorBank.h must include what it uses.
#include "ModalResonatorBank.h"

void modalResonatorBankHeaderTest(float* samples, float* right, size_t len){
  ModalResonatorBank* bank = ModalResonatorBank::create(48000, 16);
  bank->setMode(0, 440, 1, 1, 1, 1);
  PlateModel plate;
  bank->setPlate(plate, 8);
  bank->process(samples, samples, right, len);
  ModalResonatorBank::destroy(bank);
}
