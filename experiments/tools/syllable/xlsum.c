/* xlsum.c -- count-pass sink for the external L-long matches experiment.
 *
 * Reads match text on stdin and prints one line "lines bytes sumlen" (lines and bytes equal `wc -lc`).
 *   fp-pbwt  : MATCH\tq\th\tstart\tend\tlen        (first token MATCH)      sumlen += end - start
 *   Syllable : qID-a\tpID-b\tstart\tend[\tlen]      (upstream sites mode: 4 fields)  sumlen += end - start
 * The format is decided per line: starts with "MATCH\t" -> start,end are fields 4,5 (1-based), else fields 3,4.
 * A line whose start/end do not parse (missing, empty or non-numeric, or end < start) is counted in lines/bytes but not in sumlen;
 * a fourth output column `bad` is printed only if bad > 0, so a clean run prints exactly "lines bytes sumlen".
 * `lines` = number of '\n' (like wc -l). A last line without '\n' is parsed (sumlen / bad) but not counted in `lines`.
 * Speed: 1 MiB read buffer, one memchr per line, forward parse of the two numbers only (no stdio, no per-byte state machine).
 * build: cc -O2 -o xlsum xlsum.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <errno.h>

#define BUFSZ (1u << 20)
#define MAXLINE (1u << 16) /* longest line kept across a read boundary; longer lines are parsed as bad */

typedef unsigned long long u64;

static u64 lines, bytes, sumlen, bad;

/* parse one line [s, e) (e excludes '\n'); adds to sumlen or bad. The byte at e is readable (newline or the buffer terminator). */
static inline void parse_line(const char *s, const char *e) {
	int nskip = (e - s >= 6 && memcmp(s, "MATCH\t", 6) == 0) ? 3 : 2;
	const char *p = s;
	while (nskip--) {
		while (p < e && *p != '\t') p++;
		if (p == e) goto badline;
		p++;
	}
	{
		u64 a = 0, b = 0;
		const char *d = p;
		while (p < e && (unsigned)(*p - '0') < 10u) a = a * 10 + (u64)(*p++ - '0');
		if (p == d || p == e || *p != '\t') goto badline;
		p++;
		d = p;
		while (p < e && (unsigned)(*p - '0') < 10u) b = b * 10 + (u64)(*p++ - '0');
		if (p == d || b < a) goto badline;
		if (p < e && *p != '\t' && !(*p == '\r' && p + 1 == e)) goto badline;
		sumlen += b - a;
		return;
	}
badline:
	bad++;
}

int main(void) {
	static char buf[BUFSZ + MAXLINE + 1];
	size_t carry = 0; /* bytes of an unfinished line at the start of buf */
	for (;;) {
		ssize_t n = read(0, buf + carry, BUFSZ);
		if (n < 0) {
			if (errno == EINTR) continue;
			perror("xlsum: read");
			return 1;
		}
		if (n == 0) break;
		bytes += (u64)n;
		char *end = buf + carry + n;
		char *s = buf, *nl;
		while ((nl = memchr(s, '\n', (size_t)(end - s))) != NULL) {
			lines++;
			parse_line(s, nl);
			s = nl + 1;
		}
		carry = (size_t)(end - s);
		if (carry >= MAXLINE) { /* absurdly long line without newline: drop it, count it bad */
			bad++;
			carry = 0;
		} else if (carry) {
			memmove(buf, s, carry);
		}
	}
	if (carry) parse_line(buf, buf + carry); /* last line without '\n' */
	if (bad) printf("%llu %llu %llu %llu\n", lines, bytes, sumlen, bad);
	else printf("%llu %llu %llu\n", lines, bytes, sumlen);
	return 0;
}
