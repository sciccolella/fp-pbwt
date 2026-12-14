#ifndef PBIDX_H
#define PBIDX_H

#include <stdint.h>

/*
 * pbidx_t is the element type of PBWT prefix (a) and divergence (d) arrays.
 * Row counts (~2*nsamples) and column counts (up to a few million, e.g.
 * ~6.2M for the largest 1000G phase3 chromosome) both fit comfortably in
 * 32 bits, so uint32_t roughly halves the memory traffic of every memcpy,
 * radix scatter, and reversec pass versus a size_t width.
 * Switch back to a 64-bit width by changing this typedef/macros if inputs
 * ever exceed UINT32_MAX rows or columns.
 */
typedef uint32_t pbidx_t;
#define PBIDX_FMT "%u"
#define PBIDX_MAX UINT32_MAX

#endif /* PBIDX_H */
