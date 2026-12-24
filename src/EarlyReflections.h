#ifndef __EarlyReflections_h__
#define __EarlyReflections_h__

#include <stdint.h>
#include <string.h>
#include <cmath>
#include "owlmath.h"
#include "DelayLine.h"
#include "RandomLFO.h"
#include "DspHelpers.h"

/**
 * Early reflections as a sparse tapped FIR (Moorer 1979): each output is
 *
 *   y_c(n) = sum_m g_c(m) x(n - k_c(m))
 *
 * over its own table of taps, read from one shared DelayLine in contiguous
 * block runs. A table comes from one of three sources:
 *
 * - setTaps(): times (seconds) and gains as given.
 * - scatter(): `count` seeded taps over `length` seconds, one in each grid
 *   cell at a random place, random signs, with a DECAY (10^(-3 t / T60)),
 *   GATE (flat) or REVERSE (10^(-3 (length - t) / T60)) envelope, scaled to
 *   unit energy: the gated and reverse programs of the 80s units. Each
 *   output has its own sequence from the seed.
 * - setRoom(): a shoebox room's image sources (Allen & Berkley 1979) up to
 *   a reflection order, the geometry-to-taps half of a scattering delay
 *   network (De Sena et al. 2015) without its recursive part: a source and
 *   a listener inside a room of Lx by Ly by Lz metres, the two outputs'
 *   receivers spaced along x. The image of order n = |i| + |j| + |k| has,
 *   along x (y and z alike),
 *
 *     x_i = i Lx + xs (i even),  x_i = (i + 1) Lx - xs (i odd),
 *
 *   delay d / c and gain
 *
 *     beta_x0^h_x0 beta_x1^h_x1 ... beta_z1^h_z1 d0 / d,
 *
 *   with d its distance to the receiver, d0 the source's distance to the
 *   listener (the direct path at gain 1 for a receiver at the listener),
 *   beta_w wall w's pressure reflection coefficient and h_w the image's
 *   hits on it: along x, for i > 0, ceil(i / 2) on the x = Lx wall (x1) and
 *   floor(i / 2) on x = 0 (x0), for i < 0 the other way round. With every
 *   wall alike that is beta^n d0 / d. An image with a gain of 0 (it hits a
 *   wall of 0) is no tap. The direct path is a tap only if asked for.
 *   The image count grows as 4 pi (c t)^3 / (3 V): the echo density's
 *   build-up, complete up to the time the order limit reaches.
 *
 * Every table is a pattern at size 1; setSize() scales its times (the
 * "size spreads the taps" control) and keeps the gains. Taps land on whole
 * samples: taps that share one and a group are summed, and taps past the
 * line (maxLength seconds, after the size) are dropped, as are a pattern's
 * taps past maxTaps (setRoom() and setTaps() keep the earliest).
 *
 * Tap groups: every tap is in one of MAX_GROUPS groups (group 0 unless
 * setTaps() or setRoom() says otherwise), and each group's taps of an
 * output are summed and then go through that group's first-order shelf,
 * setGroupFilter(): a gain of `low` at DC and `high` at Nyquist, the pole at
 * `frequency` (bilinear, prewarped), so
 *
 *   H_g(z) = (b0 + b1 z^-1) / (1 + a1 z^-1),  K = tan(pi f / sr),
 *   b0 = (low K + high) / (K + 1),  b1 = (low K - high) / (K + 1),
 *   a1 = (K - 1) / (K + 1)
 *
 * (high 0: a one-pole lowpass; high < low: wall absorption, which an
 * image-source model applies once per reflection, so setRoom() can put each
 * order in its own group). A group with low = high = 1 (the default) is not
 * filtered: its taps add straight into the output, so a table with no
 * filtered group renders exactly as one without groups. The filters are
 * part of the table: setGroupFilter() crossfades like any change, the new
 * table's filters starting from the old one's state.
 *
 * A change to the table while running (any setter but setFadeLength())
 * crossfades from the old table to the new over setFadeLength() samples
 * (default DEFAULT_FADE, sin^2, equal gain), so a size control can move
 * live; a change during a fade waits for it to end. Before the first
 * process() after create() or clear(), or with a fade length of 0, a change
 * applies at once. The getters show the table in use.
 *
 * Cost: one multiply-add per tap per output per sample, plus three
 * multiplies per filtered group used by an output, twice that during a
 * fade. A setter costs a few operations per tap (setRoom(): per image, with
 * a sqrtf and a powf per distinct coefficient of the walls it hits),
 * plus sorting: not for per-block modulation, but fine
 * for a knob, since the fade hides the jump. All of that lands in the call
 * that makes the change; setStagedUpdate() spreads scatter()'s pattern and
 * the table's derive over the following process() calls instead, at most
 * STAGE_TAPS taps of a pattern or one output's table per call.
 *
 * Memory: one DelayLine of maxLength * sr + CHUNK + 1 samples rounded up to
 * a power of two (lands in SDRAM past a few hundred ms), 27 bytes per tap
 * per output (pattern, current and next table) and MAX_GROUPS * CHUNK
 * floats for the groups' sums, sized at create(); nothing is allocated while
 * processing.
 */
class EarlyReflections {
public:
  /** Block process() works on chunks of at most CHUNK frames */
  static constexpr size_t CHUNK = 64;
  static constexpr size_t MAX_OUTPUTS = 2;
  static constexpr size_t DEFAULT_FADE = 1024;
  static constexpr size_t MAX_GROUPS = 4;
  /** A staged scatter() writes at most this many taps of a pattern per process() call */
  static constexpr size_t STAGE_TAPS = 128;

  enum Shape {
    DECAY,
    GATE,
    REVERSE
  };

  /** A shoebox room for setRoom(); positions in metres from one corner */
  struct Room {
    float size[3] = {6.0f, 4.0f, 3.0f};
    float source[3] = {1.5f, 1.3f, 1.2f};
    float listener[3] = {4.1f, 2.2f, 1.5f};
    /** Distance between the two outputs' receivers along x (metres) */
    float spacing = 0.2f;
    /** Pressure reflection coefficient of every wall, 0 to 1 */
    float reflection = 0.8f;
    /**
     * Each wall's own coefficient, 0 to 1, in place of `reflection`: the
     * walls at x = 0, x = Lx, y = 0, y = Ly, z = 0, z = Lz. Negative (the
     * default): `reflection`.
     */
    float walls[6] = {-1.0f, -1.0f, -1.0f, -1.0f, -1.0f, -1.0f};
    /** Highest reflection order */
    int order = 3;
    /** Include the direct path as a tap */
    bool direct = false;
    /** Speed of sound (m/s) */
    float c = 343.0f;
    /**
     * Tap groups by reflection order, 1 to MAX_GROUPS: order n in group
     * min(n, groups) - 1, the direct path in group 0
     */
    int groups = 1;
  };

private:
  struct Table {
    uint32_t* offsets; // outputs * capacity, ascending per output
    float* gains;
    uint8_t* groups;
    size_t count[MAX_OUTPUTS];
    // per group: the shelf, whether it filters at all, and its state per output
    float b0[MAX_GROUPS], b1[MAX_GROUPS], a1[MAX_GROUPS];
    bool filtered[MAX_GROUPS];
    float state[MAX_OUTPUTS][MAX_GROUPS];
    // the filtered groups each output's taps use, a bit per group
    uint32_t active[MAX_OUTPUTS];
  };

  DelayLine<NO_INTERPOLATION>* line;
  size_t outputs;
  size_t capacity;  // taps per output
  float sr;
  float maxLength;
  size_t maxOffset;
  float size;
  // the pattern at size 1, ascending in time per output
  float* times;
  float* amps;
  uint8_t* groupOf;
  size_t patternCount[MAX_OUTPUTS];
  float groupLow[MAX_GROUPS], groupHigh[MAX_GROUPS], groupFrequency[MAX_GROUPS];
  float* groupSum; // MAX_GROUPS * CHUNK
  Table tables[2];
  Table* current;
  Table* next;
  size_t fadeLength;
  size_t fadeTotal, fadePosition;
  bool fading, pending, running;
  bool blocked = false;
  // staged changes (setStagedUpdate()): scatter()'s parameters, the next
  // output to scatter (outputs: none) and where in its pattern, and the
  // next output to derive
  bool staged = false;
  size_t scatterCount = 0;
  float scatterLength = 0, scatterCell = 0, scatterRate = 0;
  Shape scatterShape = DECAY;
  uint32_t scatterSeed = 0;
  size_t scatterNext;
  size_t scatterTap = 0;
  RandomSource scatterRng;
  float scatterEnergy = 0;
  bool deriveWanted = false;
  size_t deriveNext = 0;

  EarlyReflections(float sr, float maxLength, size_t maxTaps, size_t outputs)
    : outputs(outputs), capacity(std::max(maxTaps, (size_t)1)), sr(sr), maxLength(maxLength), size(1),
      fadeLength(DEFAULT_FADE), fadeTotal(0), fadePosition(0), fading(false), pending(false), running(false),
      scatterNext(outputs) {
    maxOffset = (size_t)ceilf(maxLength * sr);
  }
  /** The line, patterns and tables, allocated and cleared: create() calls it, as constructors don't allocate */
  void init();
  ~EarlyReflections();

  /**
   * Insert a tap into output c's pattern in time order (after any equal
   * time); a full pattern keeps its earliest taps. False if not kept.
   */
  bool insert(size_t c, float t, float g, size_t group = 0);

  /** The pattern at the current size, and the group filters, into table t */
  void derive(Table* t);

  void deriveFilters(Table* t);

  /** Output c's taps of table t, after deriveFilters(t) */
  void deriveOutput(Table* t, size_t c);

  /**
   * The next table's filters continue from the current one's, where both
   * use a group; the groups it doesn't use start from rest
   */
  void carryState();

  /**
   * Up to `limit` more taps of output scatterNext's scatter() pattern, from
   * the stored parameters, then its unit-energy scale once all are there.
   * The default path calls it with no limit for every output in turn, so it
   * is the same arithmetic staged or not.
   */
  void scatterPart(size_t limit);

  /** The staged scatter() taps not yet written, at once */
  void finishScatter(){
    while(scatterNext < outputs)
      scatterPart(capacity);
  }

  /**
   * One step of a staged change, at the start of process(): the next
   * STAGE_TAPS taps of a scatter() pattern; else, once no fade runs (the
   * fade renders the next table), the next output's taps of the next table. After the
   * last output's taps the new table starts its fade, or applies with a
   * fade length of 0. A change during the steps starts the taps again from
   * output 0, so the table always comes from one pattern and size.
   */
  void step();

  /** Apply the pattern: at once, or by a fade, or after the fade running */
  void update();

  void swapTables(){
    Table* t = current;
    current = next;
    next = t;
  }

  void endFade();

  /** out[i] += g x(first + i), wrapping */
  static void accumulate(const float* data, size_t mask, size_t first, float g, float* out, size_t len);

  /**
   * out[i] += g[0] p[0][i] + ... + g[3] p[3][i]: four taps in one pass, four
   * samples at a time, so out is loaded and stored once per four taps and
   * the four sums are independent (the Cortex-M7 doesn't wait on one
   * multiply-add's result for the next)
   */
  static void accumulate4(const float* const* p, const float* g, float* out, size_t len);

  /**
   * accumulate() of every tap, four at a time where none of the four
   * wraps round the line; a tap that wraps goes on its own
   */
  static void renderBlocked(const float* data, size_t mask, size_t base, const uint32_t* k, const float* g,
                            size_t count, float* out, size_t len);

  /** Output c of table t for the chunk, the last len samples written */
  void render(Table* t, size_t c, float* out, size_t len);

  static float clampf(float x, float lo, float hi){
    return x < lo ? lo : x > hi ? hi : x;
  }

  /**
   * The product of beta[w]^hits[w] over the six walls. Walls of the same
   * coefficient share one powf() of their summed hits, so with every wall
   * alike it is powf(beta, n), the order-n gain, to the bit.
   */
  static float wallGain(const float* beta, const int* hits);

  /** Hits of image i on an axis's walls at 0 and at l */
  static void wallHits(int i, int* low, int* high);

  /** Image coordinate i along an axis of length l, source at s */
  static float image(int i, float l, float s){
    return (i & 1) ? (float)(i + 1) * l - s : (float)i * l + s;
  }

public:
  /**
   * Output c's pattern: n taps at times (seconds, at size 1) with gains, in
   * groups (0 to MAX_GROUPS - 1; NULL: all in group 0)
   */
  void setTaps(size_t c, const float* t, const float* g, size_t n, const uint8_t* groups = NULL);
  /** The same taps on every output */
  void setTaps(const float* t, const float* g, size_t n, const uint8_t* groups = NULL);

  /**
   * Group `group`'s shelf: gain `low` at DC, `high` at Nyquist, the pole at
   * `frequency` Hz (clamped to 1 Hz to 0.49 sr); low = high = 1 (the
   * default) leaves the group unfiltered
   */
  void setGroupFilter(size_t group, float low, float high, float frequency);
  /** As set, not necessarily the table in use (during a fade or a wait) */
  float getGroupLow(size_t group) const {
    return group < MAX_GROUPS ? groupLow[group] : 1;
  }
  float getGroupHigh(size_t group) const {
    return group < MAX_GROUPS ? groupHigh[group] : 1;
  }
  float getGroupFrequency(size_t group) const {
    return group < MAX_GROUPS ? groupFrequency[group] : 0;
  }
  /** The table in use's filter coefficients for a group (b0, b1, a1) */
  void getGroupCoefficients(size_t group, float* b0, float* b1, float* a1) const {
    group = std::min(group, MAX_GROUPS - 1);
    *b0 = current->b0[group];
    *b1 = current->b1[group];
    *a1 = current->a1[group];
  }

  /**
   * `count` seeded taps (at most maxTaps) over `length` seconds, one per
   * grid cell of length / count, with the envelope `shape` (t60 for DECAY
   * and REVERSE; INFINITY or GATE for flat), unit energy per output
   */
  void scatter(size_t count, float length, Shape shape, float t60, uint32_t seed);

  /**
   * The image sources of a shoebox room up to room.order, within maxLength
   * seconds at size 1, the earliest maxTaps per output. Positions are
   * clamped inside the room. Returns the taps kept for output 0.
   */
  size_t setRoom(const Room& room);

  /** Scale the pattern's times (0.01 to 16; default 1), keeping the gains */
  void setSize(float scale);
  float getSize() const {
    return size;
  }
  /**
   * Render four taps per pass over the chunk instead of one (tables with no
   * filtered group; a filtered table renders as before). The same sums in
   * another order, so the output differs from the default by float
   * rounding; on the Cortex-M7 it takes about a third of the instructions
   * per tap. Off by default.
   */
  void setBlockedRender(bool on){
    blocked = on;
  }
  bool isBlockedRender() const {
    return blocked;
  }
  /**
   * Spread a change made while running over the process() calls that
   * follow, so no call carries all of it: a scatter() of n taps takes
   * ceil(n / STAGE_TAPS) calls per output for the patterns, then one per
   * output for the taps (six for 256 taps on 2 outputs); a size,
   * setTaps(), setRoom() or filter change, the taps' calls alone. The pattern steps
   * may run during a fade; the taps wait for its end, as a change during a
   * fade does. The new table then fades in (or applies, with a fade length
   * of 0) in the call of the last step: the same table and fade as by
   * default, that many calls later. Before
   * the first process(), a change still applies at once. Off by default;
   * turning it off completes a staged change at once.
   */
  void setStagedUpdate(bool on);
  bool isStagedUpdate() const {
    return staged;
  }
  /** A staged change is still being worked through */
  bool isStaging() const {
    return scatterNext < outputs || deriveWanted;
  }
  /** Crossfade length for table changes, in samples; 0 changes at once */
  void setFadeLength(size_t samples){
    fadeLength = samples;
  }
  size_t getFadeLength() const {
    return fadeLength;
  }
  bool isFading() const {
    return fading;
  }

  size_t getOutputs() const {
    return outputs;
  }
  size_t getMaxTaps() const {
    return capacity;
  }
  /** Taps of output c in the pattern, before rounding, merging and the size */
  size_t getPatternCount(size_t c) const {
    return c < outputs ? patternCount[c] : 0;
  }
  float getPatternTime(size_t c, size_t m) const {
    return times[c * capacity + m];
  }
  float getPatternGain(size_t c, size_t m) const {
    return amps[c * capacity + m];
  }
  size_t getPatternGroup(size_t c, size_t m) const {
    return groupOf[c * capacity + m];
  }
  /** Taps of output c in the table in use */
  size_t getTapCount(size_t c) const {
    return c < outputs ? current->count[c] : 0;
  }
  /** Delay of tap m of output c, in samples */
  uint32_t getTapOffset(size_t c, size_t m) const {
    return current->offsets[c * capacity + m];
  }
  float getTapGain(size_t c, size_t m) const {
    return current->gains[c * capacity + m];
  }
  size_t getTapGroup(size_t c, size_t m) const {
    return current->groups[c * capacity + m];
  }
  float getSampleRate() const {
    return sr;
  }
  /** Longest tap delay in seconds */
  float getMaxLength() const {
    return maxLength;
  }
  /**
   * Clear the line and the group filters; a fade running completes at once,
   * and the next change before process() applies at once
   */
  void clear();

  /** Output 0 of in; in and out may be the same */
  void process(const float* in, float* out, size_t len){
    float* outs[1] = {out};
    process(in, outs, len, 1);
  }
  /** Outputs 0 and 1 (create() with 2 outputs); in may be left or right */
  void process(const float* in, float* left, float* right, size_t len){
    float* outs[2] = {left, right};
    process(in, outs, len, 2);
  }
  /** Output 0 over the shorter of input and output; the rest of output is left as it was */
  void process(FloatArray input, FloatArray output){
    process(input.getData(), output.getData(), std::min(input.getSize(), output.getSize()));
  }
  /** The first n outputs (at most getOutputs()) */
  void process(const float* in, float* const* outs, size_t len, size_t n);

  /**
   * Taps up to maxLength seconds (after setSize()), at most maxTaps per
   * output, with 1 or 2 outputs; the table starts empty
   */
  static EarlyReflections* create(float sr, float maxLength, size_t maxTaps, size_t outputs = 1);
  static void destroy(EarlyReflections* obj){
    delete obj;
  }
};

#endif /* __EarlyReflections_h__ */
