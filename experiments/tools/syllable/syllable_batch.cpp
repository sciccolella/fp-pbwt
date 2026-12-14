// syllable_batch.cpp -- batch driver for Syllable-PBWT (external L-long matches), no server / client / FIFO.
// Part of the external long-match experiment.
//
// The unmodified upstream SyllableQuery.cpp is included (include path given at build time with -I, see ../build.sh).
// Upstream semantics are untouched: this file only calls precompute / save / load / query(int L) and times them.
//
//   syllable_batch index PANEL.vcf SAVE [B]      precompute + save (B = 64 or 128, default 128)
//   syllable_batch query SAVE Q.vcf L OUT        load + query, unit = sites (L >= 2B-1), OUT may be /dev/null or /dev/stdout
//
// Timing lines go to stderr, one per phase, tab separated key=value:
//   SYL_PHASE <phase> wall=<s> cpu=<s> maxrss_kb=<kB> ...   (phase = precompute | save | load | query)
//   SYL_DONE  <index|query> total_wall=<s> maxrss_kb=<kB> M=<haps> N=<sites> B=<bits> [L=<L>]
// wall = CLOCK_MONOTONIC, cpu = process user+sys (CLOCK_PROCESS_CPUTIME_ID), maxrss_kb = getrusage peak so far (whole process).
// Exit status: 0 ok, 1 usage error, 2 any upstream error code (message = the one upstream's server.cpp prints).
#include <ctime>
#include <cstdio>
#include <cstdlib>
#include <sys/resource.h>

#include "SyllableQuery.cpp"

static double now(clockid_t c) {
	timespec t;
	clock_gettime(c, &t);
	return t.tv_sec + t.tv_nsec * 1e-9;
}
static long maxrss_kb() {
	rusage ru;
	getrusage(RUSAGE_SELF, &ru);
	return ru.ru_maxrss;
}

struct Phase {
	const char *name;
	double w0, c0;
	explicit Phase(const char *n) : name(n), w0(now(CLOCK_MONOTONIC)), c0(now(CLOCK_PROCESS_CPUTIME_ID)) {}
	double end() const {
		double w = now(CLOCK_MONOTONIC) - w0, c = now(CLOCK_PROCESS_CPUTIME_ID) - c0;
		fprintf(stderr, "SYL_PHASE\t%s\twall=%.3f\tcpu=%.3f\tmaxrss_kb=%ld\n", name, w, c, maxrss_kb());
		return w;
	}
};

// messages copied from upstream server.cpp
static int fail_msg(const string &msg) {
	cerr << msg << endl;
	return 2;
}

template<class T>
static int do_index(const char *panel, const char *save, double t0) {
	SyllableQuery<T> sq;
	{
		Phase p("precompute");
		int code = sq.precompute(panel);
		p.end();
		if (code == 1) return fail_msg("Input file does not exist or cannot be read.");
		if (code == 2) return fail_msg("Input file not in VCF format.");
	}
	{
		Phase p("save");
		int code = sq.save(save);
		p.end();
		if (code == 1) return fail_msg("Save file cannot be written to.");
	}
	fprintf(stderr, "SYL_DONE\tindex\ttotal_wall=%.3f\tmaxrss_kb=%ld\tM=%d\tN=%d\tB=%d\n", now(CLOCK_MONOTONIC) - t0, maxrss_kb(), sq.M, sq.N, sq.B);
	return 0;
}

template<class T>
static int do_query(const char *save, const char *qvcf, int L, const char *out, double t0) {
	SyllableQuery<T> sq;
	{
		Phase p("load");
		int code = sq.load(save);
		p.end();
		if (code == 1) return fail_msg("Load file does not exist or cannot be read.");
		if (code == 2) return fail_msg("Load file is incomplete.");
		if (code == 3) return fail_msg(string("The specified --bits value, ") + to_string(sizeof(T) * 8) + ", does not coincide with the one in the load file, " + to_string(sq.B) + ".");
	}
	{
		Phase p("query");
		int code = sq.query(qvcf, out, L);
		p.end();
		if (code == 1) return fail_msg("Query file does not exist or cannot be read.");
		if (code == 2) return fail_msg(string("Output file ") + out + " cannot be written to.");
		if (code == 4) return fail_msg("The query length, " + to_string(L) + " sites, is less than the minimum allowable query length, " + to_string(sq.minSiteL) + " sites.");
		if (code == 5) return fail_msg("Query file not in VCF format or has a different number of sites from the initial panel.");
		if (code != 0) return fail_msg("Unknown query error code " + to_string(code));
	}
	fprintf(stderr, "SYL_DONE\tquery\ttotal_wall=%.3f\tmaxrss_kb=%ld\tM=%d\tN=%d\tB=%d\tL=%d\n", now(CLOCK_MONOTONIC) - t0, maxrss_kb(), sq.M, sq.N, sq.B, L);
	return 0;
}

static int usage() {
	fprintf(stderr,
	        "usage: syllable_batch index PANEL.vcf SAVE [B]\n"
	        "       syllable_batch query SAVE Q.vcf L OUT\n"
	        "  B = 64 or 128 (default 128); L in sites, L >= 2B-1; OUT = file, /dev/null or /dev/stdout\n");
	return 1;
}

int main(int argc, char **argv) {
	double t0 = now(CLOCK_MONOTONIC);
	if (argc < 2) return usage();
	string cmd = argv[1];
	if (cmd == "index") {
		if (argc < 4 || argc > 5) return usage();
		int B = 128;
		if (argc == 5) {
			try { B = stoi(argv[4]); }
			catch (exception &e) { B = 0; }
		}
		if (B != 64 && B != 128) {
			cerr << "--bits must be set to 64 or 128 (128 by default)." << endl;
			return 1;
		}
		return B == 64 ? do_index<unsigned long long>(argv[2], argv[3], t0) : do_index<unsigned __int128>(argv[2], argv[3], t0);
	}
	if (cmd == "query") {
		if (argc != 6) return usage();
		int L;
		try { L = stoi(argv[4]); }
		catch (exception &e) {
			cerr << "Length must be a number." << endl;
			return 1;
		}
		// B is stored in the save file as: int M, int N, int B (see SyllableQuery::save): peek at it to pick the syllable type
		int hdr[3];
		FILE *f = fopen(argv[2], "rb");
		if (!f) return fail_msg("Load file does not exist or cannot be read.");
		size_t got = fread(hdr, sizeof(int), 3, f);
		fclose(f);
		if (got != 3) return fail_msg("Load file is incomplete.");
		if (hdr[2] == 64) return do_query<unsigned long long>(argv[2], argv[3], L, argv[5], t0);
		if (hdr[2] == 128) return do_query<unsigned __int128>(argv[2], argv[3], L, argv[5], t0);
		return fail_msg("The specified --bits value, 64 or 128, does not coincide with the one in the load file, " + to_string(hdr[2]) + ".");
	}
	return usage();
}
