// vim:ft=c
#ifndef BFPBWT_IO_H
#define BFPBWT_IO_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <stdint.h>

#define BFGETCOLI_BUF_SIZE 128
#define BFGETCOLWR_BUF_SIZE 2

// NOTE: this requires huge pages to be reserved *before* running the tool.
// This program cannot itself reserve huge pages and, on some systems,
// this action requires special privileges;
// hence the presence of the following macro as this feature must be
// intentionally activated and setup beforehand
//
/*#define __USE_MAP_HUGETLB*/
#if defined(MAP_HUGETLB) && defined(__USE_MAP_HUGETLB)
#define __MMAP_FLAGS (MAP_PRIVATE | MAP_HUGETLB)
#else
#define __MMAP_FLAGS (MAP_PRIVATE)
#endif

// BCF build only (iobcf.c). -@ N: give every BCF reader opened through
// iobcf_open() its own pool of N htslib decompression threads (0 = off, the
// default). iobcf_set_threads() is called once, before the first iobcf_open().
struct bcf_srs_t;
void iobcf_set_threads(int n);
// -q QUERY (opt-in, NULL = off): called once, before the first iobcf_open().
// Every reader then also opens QUERY and reads it in lockstep (same sites
// checked record by record); fgetrc() reports 2 * (Sp + Sq) rows and the
// record readers fill row[0, 2Sp) with the panel, row[2Sp, R) with the query.
void iobcf_set_query(const char *qpath);
// bcf_sr_init() + (threads if -@) + bcf_sr_add_reader() (+ the query reader
// with -q); free with iobcf_close(), which also frees the thread pools and the
// query reader
struct bcf_srs_t *iobcf_open(const char *fname);
void iobcf_close(struct bcf_srs_t *sr);

// fillpar: the window reader split in two.  The reader
// thread only frames: iobcf_frame64() takes the next (up to) 64 records out of
// the reader (by pointer, no copy; with -q both files, in lockstep, with the
// site checks of the record step) into a frame and returns how many (< 64 only
// at the end of the file).  Any thread then packs a frame: iobcf_pack64() ->
// c[0..n) (bit t of c[r] = allele of record t) and n1[0..64) (ones per record,
// 0 past the frame), exactly the words and counts fgetcoliw64rn() gives.  A
// frame is used by one thread at a time; pack scratch is per thread.
typedef struct iobcf_frame iobcf_frame_t;
iobcf_frame_t *iobcf_frame_new(void *fd);
void iobcf_frame_free(iobcf_frame_t *f);
int iobcf_frame64(void *fd, iobcf_frame_t *f);
void iobcf_pack64(void *fd, const iobcf_frame_t *f, size_t n, uint64_t *c,
                  uint32_t *n1);

// fillpar: the team inflates BGZF itself (iobcf.c has
// the design).  iobcf_raw_probe(): 1 iff FILE is a local regular BGZF file
// (standard BC extra field) holding BCF 2.2, on Linux; otherwise fillpar
// reads through htslib.  iobcf_raw_open(fd, FILE, QFILE, NWIN, T): fd is
// main's htslib reader of FILE (headers, sample counts, GT ids, the -q pair);
// QFILE (-q only, NULL = the query stays on htslib) a query file that passed
// the probe, inflated by the team too; NWIN the windows framed but not yet
// packed at most; T the team size.
// Thread 0: iobcf_raw_setlow(f) (the rings' oldest live bytes: the oldest
// frame not yet packed, or NULL: the window being framed), iobcf_raw_frame64()
// (-1: not ready; else the window's records, < 64 only at the end),
// iobcf_raw_discover() (up to 64 BGZF blocks per stream, 0: none or no room),
// iobcf_raw_grow(quiet) when stuck.  Any thread: iobcf_raw_task(tid) inflates
// one block (0: none ready), iobcf_raw_pack64() packs a frame as iobcf_pack64.
typedef struct iobcf_raw iobcf_raw_t;
int iobcf_raw_probe(const char *path);
iobcf_raw_t *iobcf_raw_open(void *fd, const char *path, const char *qpath,
                            size_t nwin, int T);
void iobcf_raw_close(iobcf_raw_t *r);
int iobcf_raw_streams(const iobcf_raw_t *r);
void iobcf_raw_setlow(iobcf_raw_t *r, const iobcf_frame_t *f);
int iobcf_raw_frame64(iobcf_raw_t *r, iobcf_frame_t *f);
int iobcf_raw_discover(iobcf_raw_t *r);
int iobcf_raw_grow(iobcf_raw_t *r, int quiet);
int iobcf_raw_task(iobcf_raw_t *r, int tid);
void iobcf_raw_pack64(iobcf_raw_t *r, const iobcf_frame_t *f, size_t n,
                      uint64_t *c, uint32_t *n1);
// iobcf_tls_free(): the calling thread's pack buffers (iobcf_pack64, iobcf_raw_pack64) are freed
void iobcf_tls_free(void);

// get row and column count from file
void fgetrc(void *fd, size_t *nr, size_t *nc);

// File GET COLumn I
// get column i from file
// c[n] is a pointer to store the column,
// nc is total number of columns
int fgetcoli(void *fd, size_t i, size_t n, uint8_t *c, size_t nc);

// Buffered File GET COLumn Next
// get next column, using buffered freads
// c[n] is a pointer to store the column,
// nc is total number of columns
void bfgetcoln(void *fd, size_t n, uint8_t *c, size_t nc);

// Syscall Buffered File GET COLumn Next
// get next column, using buffered syscall preads
// c[n] is a pointer to store the column,
// nc is total number of columns
void sbfgetcoln(int fd, size_t n, uint8_t *c, size_t nc);

// Mmap Buffered File GET COLumn Next
// get next column, using buffered mmap access
// c[n] is a pointer to store the column,
// nc is total number of columns
void mbfgetcoln(int fd, size_t n, uint8_t *c, size_t nc);

#define FGETCOLIW_DECLARE(W)                                                   \
  void fgetcoliw##W(void *fd, size_t i, size_t n, uint64_t *c, size_t nc);     \
  void w##W##mrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,           \
                   uint64_t *c, size_t i);                                     \
  int fgetcoliw##W##r(void *fd, size_t i, size_t n, uint64_t *c, size_t nc);  \
  /* BCF reader only: as ...r, plus n1[0..64) = per-column ones */ \
  int fgetcoliw##W##rn(void *fd, size_t i, size_t n, uint64_t *c, size_t nc,  \
                       uint32_t *n1);                                          \
  void wr##W##mrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,          \
                    uint64_t *c, size_t i);                                    \
  void bfgetcolw##W##rn(void *fd, size_t n, uint64_t *c, size_t nc);           \
  int sbfgetcolw##W##rn(int fd, size_t n, uint64_t *c, size_t nc);            \
  void sbfgetcolw##W##rn_mmap(int fd, size_t n, uint64_t *c, size_t nc);

FGETCOLIW_DECLARE(8)
FGETCOLIW_DECLARE(16)
FGETCOLIW_DECLARE(32)
FGETCOLIW_DECLARE(64)

// File GET COLumn I Window General-length
// get column i*w from file,
// returing the bit-packed version of lenght w
// c[n] is a pointer to store the column,
// nc is total number of columns
void fgetcoliwg(void *fd, size_t i, size_t n, uint64_t *c, size_t nc,
                uint8_t w);

// File GET COLumn I Window General-length Reversed
// get column i*w from file,
// returing the bit-packed reversed version of lenght w
// c[n] is a pointer to store the column,
// nc is total number of columns
int fgetcoliwgr(void *fd, size_t i, size_t n, uint64_t *c, size_t nc,
                 uint8_t w);

// Buffered File GET COLumn Window General-length Reversed Next
// get next i*w column, using buffered freads
// returing the bit-packed reversed version of lenght w
// c[n] is a pointer to store the column,
// nc is total number of columns
void bfgetcolwgrn(void *fd, size_t n, uint64_t *c, size_t nc, uint8_t w);

// Syscall Buffered File GET COLumn Window General-length Reversed Next
// get next i*w column, using buffered syscall preads
// returing the bit-packed reversed version of lenght w
// c[n] is a pointer to store the column,
// nc is total number of columns
void sbfgetcolwgrn(int fd, size_t n, uint64_t *c, size_t nc, uint8_t w);

// File GET COLumn Window General-length starting at I
// get w-length bit-packed column starting at position i, using freads
// c[n] is a pointer to store the column,
// nc is total number of columns
//
// This version does not use window size to move in the file.
// It starts reading from column `i` as-is without window-offset computation
int fgetcolwgri(void *fd, size_t i, size_t n, uint64_t *c, size_t nc,
                  uint8_t w);

// Syscall File GET COLumn Window General-length starting at I
// get w-length bit-packed column starting at position i, using syscall preads
// c[n] is a pointer to store the column,
// nc is total number of columns
//
// This version does not use window size to move in the file.
// It starts reading from column `i` as-is without window-offset computation
void sfgetcolwgri(int fd, size_t i, size_t n, uint64_t *c, size_t nc,
                   uint8_t w);

void spfgetcolwgri(int fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w);
void fgetcolwgri_mmap(uint8_t *fdmm, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w);

// Window MeRGe Shift I:
// merge windows `wc[n]` and `wp[n]`, storing in `c`
// with `n` number of rows, shifting `-i` positions
static inline void wmrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,
                   uint64_t *c, size_t i, uint8_t w) {
  // How it works
  // |    wp    |    wc    |
  // | '. . . .'| '. . . .'|
  // |    w1    |    w2    |
  // i = 2
  // |  . .'. . |  . .'. . |
  // c1:
  //   w1 & ((1<<i) -1)
  //            c2:
  //              w2 >> i
  // c = (c1 << (w-i)) | c2
  uint64_t c1;
  for (size_t r = 0; r < n; r++) {
    c1 = wp[r] & ((1 << i) - 1);
    c[r] = (c1 << (w - i)) | (wc[r] >> i);
  }
}

// Window-Reverse MeRGe Shift I:
// merge windows `wc[n]` and `wp[n]`, storing in `c`
// with `n` number of rows, shifting `-i` positions
static inline void wrmrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,
                    uint64_t *c, size_t i, uint8_t w) {
  // How it works: similary to `wmrgsi`, but now windows are reversed
  //  |   wp  |   wc  |
  //  | abcde | 12345 |
  //  |  w1   |  w2   |
  //
  //  Represented as
  //    edcba   54321
  //  Suppose w=5 i=2, result would be
  //    de123
  //  represented as
  //    321ed
  // c1:
  //    w1 >> (w-i)
  //            c2:
  //              w2 << i
  // c = c1 | c2
  uint64_t mask = (UINT64_MAX >> (64 - w));
  for (size_t r = 0; r < n; r++) {
    c[r] = (wp[r] >> (w - i)) | ((wc[r] << i) & mask);
  }
}

#endif // !BFPBWT_IO_H
