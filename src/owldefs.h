#ifndef __owldefs_h__
#define __owldefs_h__

/* Definitions shared by the library's headers. owlmath.h includes this, so every header that includes owlmath.h
 * has them. */

/* OWL_INLINE: for a small function called per sample, inlined in every build, at -Os (native Release) as at -O3.
 * A lambda cannot be declared inline: give it __attribute__((always_inline)) instead. */
#if defined(__GNUC__) || defined(__clang__)
#define OWL_INLINE inline __attribute__((always_inline))
#else
#define OWL_INLINE inline
#endif

#endif /* __owldefs_h__ */
