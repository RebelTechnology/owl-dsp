#ifndef __ModalResonatorBank_h__
#define __ModalResonatorBank_h__

#include <stdint.h>
#include "owlmath.h"
#include "FloatArray.h"

/** One mode of a ModalResonatorBank: frequency (Hz), T60 (s; <= 0 for no decay),
 * input gain and left and right output gains. */
struct ModalMode {
  float frequency;
  float t60;
  float input;
  float left;
  float right;
};

/**
 * A Kirchhoff thin plate, simply supported on all four edges, for
 * ModalResonatorBank::setPlate(). Its modes (Leissa 1969) are
 *
 *   f_mn = (pi / 2) sqrt(D / (rho h)) ((m / Lx)^2 + (n / Ly)^2),
 *   D = E h^3 / (12 (1 - nu^2)),   m, n = 1, 2, ...
 *
 * with shapes sin(m pi x / Lx) sin(n pi y / Ly). The loss is
 * sigma(f) = sigma0 + sigma2 f^2 (Bilbao 2009's frequency-dependent plate
 * loss), T60(f) = 3 ln(10) / sigma(f), set by the T60 at DC (t60Low) and at
 * highFrequency (t60High); sigma2 is held >= 0, so the T60 never rises with
 * frequency. Positions are relative, in (0, 1) along each side.
 * The defaults are a steel plate of the EMT 140's size.
 */
struct PlateModel {
  float width = 2;           // Lx, m
  float height = 1;          // Ly, m
  float thickness = 0.0005f; // h, m
  float youngs = 2.0e11f;    // E, Pa
  float density = 7850;      // rho, kg/m^3
  float poisson = 0.3f;      // nu
  float t60Low = 4;          // s
  float t60High = 1;         // s, at highFrequency
  float highFrequency = 4000;
  float inputX = 0.37f, inputY = 0.43f;
  float leftX = 0.81f, leftY = 0.29f;
  float rightX = 0.23f, rightY = 0.68f;
  float minFrequency = 0;    // modes below are left out
  float maxFrequency = 20000; // and above (at most 0.49 fs)
  float gain = 1;            // output scale, before the 1 / sqrt(modes) one
};

/**
 * A bank of M damped resonators with a mono input and stereo outputs.
 *
 * Each mode is a damped "magic circle" (modified coupled form; Gordon and
 * Smith 1985, Smith's phasor and coupled-form notes):
 *
 *   x' = r (x - e y) + b u,   y' = r y + e x',   out += (gL, gR) c y'
 *
 * Its matrix is r [[1, -e], [e, 1 - e^2]]: determinant r^2 and trace
 * r (2 - e^2), so the poles are r exp(+-j theta) exactly, with
 * e = 2 sin(theta / 2), theta = 2 pi f / fs. The pole radius is r for any
 * rounding of e, so r = 1 is lossless and r < 1 always decays (in single
 * precision, rounding moves a lossless mode's level within 0.15 dB over ten
 * minutes, either way: at simple fractions of fs the rounding errors repeat
 * with the phase and accumulate linearly, up to about 0.9 dB an hour, the
 * worst with fused multiply-adds, as on Cortex-M); the mapping
 * from e to the frequency is well conditioned down to DC, where the direct
 * two-pole form loses its frequency in single precision.
 * r = 10^(-3 / (T60 fs)). For a long T60, r is within a few float steps
 * of 1: a float r sets the decay only roughly (5% off at 229 s, 48 kHz),
 * and a per-sample loss of a few steps of the state's own precision is
 * rounded with a bias. So the state also takes the rest of the loss,
 * r / float(r), once every CHUNK samples of the stream (whatever the block
 * length): x and y gain x c and y c, c = CHUNK (r / float(r) - 1), from
 * 1 - r computed to full precision; and where 1 - r is below LOSS_ONLY
 * (a T60 above 75 s at 48 kHz) float(r) is 1, so all the loss is in that
 * step, a step below 6e-5 of the level. A T60 is within 0.2% up to 300 s
 * (0.5% at 1000 s). The state's orbit is an ellipse whose y extent is
 * b / cos(theta / 2) for an impulse of b; c = cos(theta / 2) brings each
 * mode's output amplitude to b gL, b gR (exactly at r = 1).
 *
 * Changes (setMode(), setModes(), setPlate() and the single setters) take
 * effect over the next process() call: e, r, b and the output gains move
 * linearly across it, from where they were to the new values, and the state
 * is kept, so a ringing mode glides to its new frequency and decay without a
 * step. The pole radius is r whatever e is, and r moves between values
 * <= 1, so a ramp is stable too.
 *
 * Only the first getModeCount() modes are processed: the cost is that count
 * times eight floating-point operations per sample (six for processMono()'s
 * one output; modes go in pairs, which share the input and output loads),
 * plus two every CHUNK samples; a ramped call adds five a mode a sample
 * (four for processMono()), the coefficients' steps. Modes dropped
 * by a smaller count fade out over the next call, then stop, and their state
 * is cleared.
 *
 * Memory: 19 floats per mode, allocated by create() (first the 8 that
 * process() reads: 7 every sample, one every CHUNK); nothing while processing. Setters compute a sine, a cosine and an exponential per mode;
 * setPlate() also sorts the modes by frequency (so a plate change moves each
 * mode to the plate's mode of the same rank): call them on a change, not
 * every block.
 */
class ModalResonatorBank {
public:
  static constexpr size_t CHUNK = 32;
  static constexpr float MAX_FREQUENCY = 0.49f; // of fs
  // 1 - r below which r is 1 and the loss is all in the CHUNK step: 32
  // float steps below 1 (a T60 of 75 s at 48 kHz)
  static constexpr float LOSS_ONLY = 1.9073486e-6f; // 2^-19
  static constexpr float MAX_ORDER = 4096;  // setPlate()'s highest m and n
  static constexpr float STATE_LIMIT = 1e15f;

private:
  struct Resonator {
    float x, y;  // state
    float e, r;  // coefficients
    float b, l, rr; // input gain, output gains (times c)
    float loss;  // CHUNK (r / float(r) - 1): the rest of r over CHUNK samples
  };
  struct Target {
    float e, r, b, l, rr, loss;
  };
  float sr;
  size_t size;
  size_t count;   // modes in use
  size_t active;  // modes processed: count, or more while dropped ones fade
  size_t phase;   // samples since the last loss step
  bool changed;
  Resonator* res;
  Target* target;
  ModalMode* modes;

  void design(size_t i);

  // the block loops, by mode pair or one mode, steady or ramped (stereo
  // false: L alone, R not touched)
  template<bool stereo>
  static void processPair(Resonator* a, Resonator* z, const float* u, float* L, float* R, size_t n);
  template<bool stereo>
  static void processOne(Resonator* a, const float* u, float* L, float* R, size_t n);
  template<bool stereo>
  static void processRamp(Resonator* a, const Target& t, float k, const float* u, float* L, float* R, size_t n);
  // processRamp() for two modes, sharing the input and output loads
  template<bool stereo>
  static void processRampPair(Resonator* a, Resonator* z, const Target& ta, const Target& tz, float k,
                              const float* u, float* L, float* R, size_t n);
  // the rest of each mode's loss over CHUNK samples
  static void processLoss(Resonator* a, size_t n);
  // a dropped mode's target: silent
  static Target fade(Target t);
  static float shape(int m, int n, float x, float y);
  template<typename Visit>
  static void plateRows(float lx, float ly, float qlo, float qhi, Visit visit);
  static size_t plateModes(float lx, float ly, float qlo, float qhi);

public:
  ModalResonatorBank(const ModalResonatorBank&) = delete;
  ModalResonatorBank& operator=(const ModalResonatorBank&) = delete;

  ModalResonatorBank(float sr, size_t size, Resonator* res, Target* target, ModalMode* modes);

  size_t getSize() const {
    return size;
  }

  float getSampleRate() const {
    return sr;
  }

  /** Modes processed: those below count; the others fade out */
  void setModeCount(size_t n){
    count = std::min(n, size);
    changed = true;
  }

  size_t getModeCount() const {
    return count;
  }

  /**
   * Mode i; i at or above the mode count raises the count to i + 1 (the
   * modes between come back as they were last set)
   */
  void setMode(size_t i, const ModalMode& m);

  void setMode(size_t i, float frequency, float t60, float input, float left, float right){
    setMode(i, ModalMode{frequency, t60, input, left, right});
  }

  void setFrequency(size_t i, float f){
    if(i < size){ modes[i].frequency = f; design(i); }
  }

  void setT60(size_t i, float t60){
    if(i < size){ modes[i].t60 = t60; design(i); }
  }

  void setInputGain(size_t i, float g){
    if(i < size){ modes[i].input = g; design(i); }
  }

  void setOutputGains(size_t i, float left, float right){
    if(i < size){ modes[i].left = left; modes[i].right = right; design(i); }
  }

  /**
   * The whole table: modes 0 to n - 1 from table (n at most getSize()),
   * and n becomes the mode count. table may be getModes().
   */
  void setModes(const ModalMode* table, size_t n);

  const ModalMode& getMode(size_t i) const {
    return modes[i];
  }

  const ModalMode* getModes() const {
    return modes;
  }

  float getFrequency(size_t i) const { return modes[i].frequency; }
  float getT60(size_t i) const { return modes[i].t60; }
  float getInputGain(size_t i) const { return modes[i].input; }
  float getLeftGain(size_t i) const { return modes[i].left; }
  float getRightGain(size_t i) const { return modes[i].right; }

  /** The plate's f_mn coefficient (pi / 2) sqrt(D / (rho h)), Hz m^2 */
  static float getPlateCoefficient(const PlateModel& p);

  /** The plate's T60 at f Hz */
  static float getPlateT60(const PlateModel& p, float f);

  /**
   * The lowest modes of a plate in [minFrequency, maxFrequency], at most
   * maxModes of them (at most getSize()), sorted by frequency, as the mode
   * table: T60 from the plate's loss, input gain the mode shape at the
   * input point, output gains the shape at each pickup, times
   * gain / sqrt(modes). The mode count becomes the number found.
   * Returns it.
   */
  size_t setPlate(const PlateModel& p, size_t maxModes = 0);

  /** Clears the state and moves every coefficient to its target at once */
  void reset();

  /** Clears the state only */
  void clear();

  /**
   * len samples of in into left and right (which it overwrites). in may be
   * left or right.
   */
  void process(const float* in, float* left, float* right, size_t len);

  /**
   * len samples of in into out (which it overwrites; in may be out): the
   * left output alone, as process() gives it.
   */
  void processMono(const float* in, float* out, size_t len);

private:
  template<bool stereo>
  void run(const float* in, float* left, float* right, size_t len);

public:
  void process(FloatArray input, FloatArray left, FloatArray right){
    process(input.getData(), left.getData(), right.getData(),
            std::min(input.getSize(), std::min(left.getSize(), right.getSize())));
  }

  static ModalResonatorBank* create(float sr, size_t modes);

  static void destroy(ModalResonatorBank* obj);
};

#endif // __ModalResonatorBank_h__
