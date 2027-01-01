/*
	Copyright (C) 2027 Bryan Little

	This file is part of RSSieve.

	RSSieve is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	RSSieve is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with RSSieve.  If not, see <https://www.gnu.org/licenses/>.
*/

/*
	RSSieve
	Bryan Little, Dec 8 2026
	
	A GPU adaptation of sr5sieve by Geoffrey Reynolds

	Required minimum OpenCL version is 1.1
	CL_TARGET_OPENCL_VERSION 110 in ocl.h

	Search limits:
	  p   3 <= pmin <= p <= pmax < 2^64 (-p and -P, inclusive)
	  k   1 <= k < 2^31
	  b   2 <= b < 2^31, not a perfect power, the same for every sequence
	  n   1 <= n < 2^31
	  c   +1 or -1, at most MAX_SEQUENCES (512) sequences, each k with each c at most once

	An input file in sr2sieve/sr5sieve ABCD format is required.

*/

#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cinttypes>
#include <math.h>
#include <ctime>
#include <chrono>
#include <string>

#include "boinc_api.h"
#include "boinc_opencl.h"
#include "ocl.h"

// console width and mode for the status line.  After the BOINC headers: on Windows they include
// winsock2.h, which has to come before windows.h.
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>		// _chsize_s, _fileno (truncate_factor_file)
#ifndef ENABLE_VIRTUAL_TERMINAL_PROCESSING
#define ENABLE_VIRTUAL_TERMINAL_PROCESSING 0x0004
#endif
#else
#include <sys/ioctl.h>
#include <sys/stat.h>	// stat (same_file)
#endif

#include "clearn.h"
#include "clearresult.h"
#include "addsmallprimes.h"
#include "getsegprimes.h"
#include "setup.h"
#include "giant.h"
#include "common.h"

#include "cl_sieve.h"
#include "verify_factor.h"
#include "checksum.h"
#include "log.h"
#include "subseq.h"

static_assert(MAX_ACTIVE_COMPONENTS_HOST == MAX_ACTIVE_COMPONENTS, "sinfo in cl_sieve.h must match kernels/setup.cl");
static_assert(sizeof(prec) == 80, "prec in cl_sieve.h must match kernels/common.cl (and REC_WORDS in kernels/giant.cl)");
// setuprecord (kernels/setup.cl) and bsgs_cost (subseq.cpp) skip any m with S*M > 2^31-1, and the
// largest m (m_cap) must always pass.  For m_cap, with S <= KCOUNT*(D/d), D/d <= QSUB <= CLS_MOD and
// num_u <= 2^31/D + 1, S*M <= KCOUNT*(2^31/PLAN_MAXM + 2*CLS_MOD).
static_assert((uint64_t)MAX_SEQUENCES * ((1ull << 31) / PLAN_MAXM + 2 * CLS_MOD) < (1ull << 31),
	      "S*M for the largest m must stay below 2^31 for every input (kernels/setup.cl, setuprecord)");


void handle_trickle_up(workStatus & st){
	if(boinc_is_standalone()) return;
	uint64_t now = (uint64_t)time(NULL);
	if( (now-st.last_trickle) > 86400 ){	// Once per day
		st.last_trickle = now;
		double progress = boinc_get_fraction_done();
		double cpu;
		boinc_wu_cpu_time(cpu);
		APP_INIT_DATA init_data;
		boinc_get_init_data(init_data);
		double run = boinc_elapsed_time() + init_data.starting_elapsed_time;
		char trickle_msg[512];
		sprintf(trickle_msg, "<trickle_up>\n"
			    "   <progress>%lf</progress>\n"
			    "   <cputime>%lf</cputime>\n"
			    "   <runtime>%lf</runtime>\n"
			    "</trickle_up>\n",
			     progress, cpu, run  );
		char variety[64];
		sprintf(variety, "rssieve_progress");
		boinc_send_trickle_up(variety, trickle_msg);
	}
}

// Status line, standalone runs on a terminal only (nothing is written when stdout is a file or
// a pipe, so logs do not fill with carriage returns):
//   45.2%  p 80596381234567890  43.40 Gp/s  ETA 00:38:22
// Updated in place every 2 seconds, fitted to the console's current width: in a narrow window the
// p value, then the rate are left out, and the line never reaches the last column, so it never
// wraps.  With erase codes (Linux terminals, Windows 10 and later with virtual terminal
// processing turned on) each update erases the rest of the line, and after the window has been
// made narrower it also erases the rows the console re-wrapped the old line onto.
struct statusState {
	std::chrono::steady_clock::time_point last;
	uint64_t last_p;
	double rate;			// p per second, smoothed
};

static int status_len = 0;		// characters of the status line on screen
static int status_width = 0;		// console width when it was written

static bool status_on(){
	static int tty = -1;
	if(tty < 0) tty = isatty(fileno(stdout)) ? 1 : 0;
	return tty == 1 && boinc_is_standalone() && !g_quiet;
}

// console width in columns, 80 if it cannot be read
static int console_width(){
	int w = 0;
#ifdef _WIN32
	CONSOLE_SCREEN_BUFFER_INFO info;
	if(GetConsoleScreenBufferInfo(GetStdHandle(STD_OUTPUT_HANDLE), &info)) w = info.srWindow.Right - info.srWindow.Left + 1;
#else
	struct winsize ws;
	if(ioctl(fileno(stdout), TIOCGWINSZ, &ws) == 0) w = ws.ws_col;
#endif
	return (w > 0) ? w : 80;
}

// true if the console takes the cursor and erase codes (ESC [ A, ESC [ J, ESC [ K)
static bool console_vt(){
	static int vt = -1;
	if(vt < 0){
#ifdef _WIN32
		HANDLE h = GetStdHandle(STD_OUTPUT_HANDLE);
		DWORD mode = 0;
		vt = (GetConsoleMode(h, &mode) &&
		      ((mode & ENABLE_VIRTUAL_TERMINAL_PROCESSING) || SetConsoleMode(h, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING))) ? 1 : 0;
#else
		const char *term = getenv("TERM");
		vt = (term && strcmp(term, "dumb") != 0) ? 1 : 0;
#endif
	}
	return vt == 1;
}

// Back to the start of the status line.  If the window was made narrower than the line, the
// console has re-wrapped it onto several rows and the cursor is on the last: go up to the first.
static void status_home(int width){
	printf("\r");
	if(console_vt() && status_len && width < status_width && status_len >= width){
		const int rows = (status_len + width - 1) / width;
		if(rows > 1) printf("\x1b[%dA", rows - 1);
	}
}

// erase the status line before other output
static void status_clear(){
	if(!status_len) return;
	const int width = console_width();
	status_home(width);
	if(console_vt()) printf("\x1b[J");
	else printf("%*s\r", std::min(status_len, width - 1), "");
	fflush(stdout);
	status_len = 0;
}

static void print_status(const workStatus &st, statusState &ss){
	if(!status_on()) return;
	const auto now = std::chrono::steady_clock::now();
	const double dt = std::chrono::duration<double>(now - ss.last).count();
	if(dt <= 0) return;
	if(st.p < ss.last_p){ ss.last = now; ss.last_p = st.p; return; }	// p went back after a factor array overflow
	const double inst = (double)(st.p - ss.last_p) / dt;
	ss.rate = (ss.rate > 0) ? 0.7 * ss.rate + 0.3 * inst : inst;
	ss.last = now;
	ss.last_p = st.p;

	const uint64_t total = st.pmax - st.pmin;
	const double frac = total ? std::min(1.0, (double)(st.p - st.pmin) / (double)total) : 1.0;

	// rate: 43.40 Gp/s
	const char *units[] = {"", "k", "M", "G", "T", "P"};
	double r = ss.rate;
	int u = 0;
	while(r >= 1000.0 && u < 5){ r /= 1000.0; ++u; }

	// time left: 00:38:22, or 3d 04:12 from one day on
	char eta[32];
	const double left = (ss.rate > 0) ? (double)(st.pmax - st.p) / ss.rate : -1;
	if(left < 0 || left > 99.0 * 86400) snprintf(eta, sizeof(eta), "--:--:--");
	else{
		const uint64_t t = (uint64_t)(left + 0.5);
		const unsigned d = (unsigned)(t / 86400), h = (unsigned)(t / 3600 % 24), m = (unsigned)(t / 60 % 60), sec = (unsigned)(t % 60);
		if(d) snprintf(eta, sizeof(eta), "%ud %02u:%02u", d, h, m);
		else snprintf(eta, sizeof(eta), "%02u:%02u:%02u", h, m, sec);
	}

	// the widest line that fits: all, without p, without p and rate
	const int width = console_width(), usable = width - 1;
	char line[128];
	int len = snprintf(line, sizeof(line), "%5.1f%%  p %" PRIu64 "  %.2f %sp/s  ETA %s", frac * 100.0, st.p, r, units[u], eta);
	if(len > usable) len = snprintf(line, sizeof(line), "%5.1f%%  %.2f %sp/s  ETA %s", frac * 100.0, r, units[u], eta);
	if(len > usable) len = snprintf(line, sizeof(line), "%5.1f%%  ETA %s", frac * 100.0, eta);
	if(len > usable){ len = (usable > 0) ? usable : 0; line[len] = 0; }

	status_home(width);
	if(console_vt()) printf("\x1b[J%s", line);		// erase from the line start to the end of the screen
	else{
		int pad = std::min(status_len, usable) - len;		// spaces over a longer previous line
		printf("%s%*s", line, (pad > 0) ? pad : 0, "");
	}
	fflush(stdout);
	status_len = len;
	status_width = width;
}

// The physical file name of a logical one (under BOINC a link in the slot directory, standalone the
// name itself).  Stops with an error if it cannot be resolved, or if the name does not fit the buffer
// (it would be cut short and name another file).
static void resolve_file_name(const char *name, char *resolved, size_t size){
	const bool ok = name != NULL && strlen(name) < size - 1
		&& boinc_resolve_filename(name, resolved, (int)size) == 0 && strlen(resolved) < size - 1;
	if(!ok){
		fprintf(stderr, "Error: cannot resolve the file name %s\n", name ? name : "(none)");
		printf("Error: cannot resolve the file name %s\n", name ? name : "(none)");
		exit(EXIT_FAILURE);
	}
}

FILE *my_fopen(const char * filename, const char * mode){
	char resolved_name[512];
	resolve_file_name(filename, resolved_name, sizeof(resolved_name));
	return boinc_fopen(resolved_name,mode);
}

#ifndef _WIN32
// Absolute name of a file that need not exist yet: the real path of its directory (which exists if
// the file can be created there; symbolic links and . or .. resolved) and the last name component.
static bool absolute_file_name(const char *name, std::string &out){
	const char *slash = strrchr(name, '/');
	std::string dir = slash ? std::string(name, slash - name) : std::string(".");
	if(dir.empty()) dir = "/";
	char *real = realpath(dir.c_str(), NULL);
	if(real == NULL) return false;
	out = std::string(real) + "/" + (slash ? slash + 1 : name);
	free(real);
	return true;
}
#endif

// True if the two names are the same file, whether or not it exists yet: the same resolved name,
// the same file under another name (POSIX: the same device and inode if both exist, otherwise the
// same absolute name; Windows: the same full path, in any case).
static bool same_file(const char *a, const char *b){
	char ra[512], rb[512];
	resolve_file_name(a, ra, sizeof(ra));
	resolve_file_name(b, rb, sizeof(rb));
	if(strcmp(ra, rb) == 0) return true;
#ifdef _WIN32
	char fa[_MAX_PATH], fb[_MAX_PATH];
	return _fullpath(fa, ra, sizeof(fa)) != NULL && _fullpath(fb, rb, sizeof(fb)) != NULL && _stricmp(fa, fb) == 0;
#else
	struct stat sa, sb;
	if(stat(ra, &sa) == 0 && stat(rb, &sb) == 0) return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
	std::string fa, fb;
	return absolute_file_name(ra, fa) && absolute_file_name(rb, fb) && fa == fb;
#endif
}

// Write a file's buffered data to the disk itself, not just to the operating system's cache, so
// that it survives a power loss: the factor file before the checkpoint that counts its lines, and the
// checkpoint before the next one is written to the other state file.
static bool sync_file(FILE *f){
	if(fflush(f) != 0) return false;
#ifdef _WIN32
	return _commit(_fileno(f)) == 0;
#else
	return fsync(fileno(f)) == 0;
#endif
}

// sync_file, then fclose even if the sync failed.  Two statements: the operands of | or || would
// not give the needed order (| is unsequenced, || skips fclose).
static bool sync_and_close_file(FILE *f){
	bool ok = sync_file(f);
	if(fclose(f) != 0) ok = false;
	return ok;
}


void cleanup( progData & pd, searchData & sd, workStatus & st ){
	ocl_free(pd.d_factor);
	ocl_free(pd.d_primes);
	ocl_free(pd.d_prec);
	ocl_free(pd.d_setup);
	ocl_free(pd.d_num_survivors);
	ocl_free(pd.d_kd);
	ocl_free(pd.d_kcnt);
	ocl_free(pd.d_tbase);
	ocl_free(pd.d_cls);
	ocl_free(pd.d_lsym);
	ocl_free(pd.d_bitmap);
	ocl_free(pd.d_sum);
	ocl_free(pd.d_check);
	ocl_free(pd.d_primecount);

	ocl_release(pd.clearn);
	ocl_release(pd.clearresult);
	ocl_release(pd.addsmallprimes);
        ocl_release(pd.getsegprimes);
	ocl_release(pd.setupprime);
	ocl_release(pd.setupk);
	ocl_release(pd.setuprecord);
	ocl_release(pd.setuptargets);
	ocl_release(pd.giant);
	ocl_release(pd.clearfactors);
}


// Hash of the input as read from the file: base, n range, signed k list and every bitmap word
// (the terms).  Computed before resuming removes the factored terms, so a checkpoint is only used
// with the same input.  The words are hashed as values, so it is the same on every computer.
uint64_t input_hash(const workStatus &st, const searchData &sd){
	uint64_t h = 0x243F6A8885A308D3ULL;
	auto add = [&h](uint64_t v){
		h = (h ^ v) * 0x9E3779B97F4A7C15ULL;
		h ^= h >> 29;
	};
	add(st.base); add(st.nmin); add(st.nmax); add((uint64_t)st.kcount);
	for(int i = 0; i < st.kcount; ++i) add((uint64_t)(int64_t)st.klist[i]);
	add(sd.bitmap_total_words);
	for(size_t w = 0; w < sd.bitmap_total_words; ++w) add(sd.bitmap[w]);
	return h;
}

// checkpoint damage check: the sum of the fields
static uint64_t state_sum(const workStatus &st){
	uint64_t sum = (uint64_t)st.version + st.subseq_q + st.input_hash
		+ st.base+st.pmin+st.pmax+st.p+st.checksum+st.primecount+st.factorcount+st.last_trickle+st.nmin+st.nmax+st.kcount+st.dupcount;
	for(int i=0; i<st.kcount && i<MAX_SEQUENCES; ++i){
		sum += st.klist[i];
	}
	return sum;
}

// Read one checkpoint file into stat.  Returns true if it can be used for this run: the same
// program version, work unit (base, p and n range, k list), input and Q, not damaged, and with a
// position in [pmin, pmax] (pmax is exclusive here, p == pmax is a complete work unit) and at most
// one factor per term of the input.
static bool load_state(const char *name, workStatus &stat, const workStatus &st, uint64_t terms){
	FILE *in = my_fopen(name, "rb");
	if(in == NULL) return false;
	const size_t got = fread(&stat, 1, sizeof(workStatus), in);
	fclose(in);
	const char *why = NULL;
	if(got >= sizeof(uint32_t) && (stat.version != CHECKPOINT_VERSION || got != sizeof(workStatus)))
		why = "was written by another program version";
	else if(got != sizeof(workStatus))
		why = "cannot be read";
	else if(stat.kcount != st.kcount || stat.base != st.base || stat.pmin != st.pmin || stat.pmax != st.pmax
		|| stat.nmin != st.nmin || stat.nmax != st.nmax || memcmp(stat.klist, st.klist, sizeof(int) * st.kcount) != 0)
		why = "is for a different work unit";
	else if(stat.input_hash != st.input_hash)
		why = "is for a different input file (the terms differ)";
	else if(stat.subseq_q != st.subseq_q)
		why = "was made with a different subsequence modulus Q";
	else if(state_sum(stat) != stat.state_sum)
		why = "is damaged (checksum mismatch)";
	else if(stat.p < stat.pmin || stat.p > stat.pmax || stat.factorcount > terms)
		why = "is damaged (position or factor count out of range)";
	if(why){
		fprintf(stderr,"Warning: checkpoint %s %s, not used\n", name, why);
		printf("Warning: checkpoint %s %s, not used\n", name, why);
		return false;
	}
	return true;
}

// checkpoint file A or B (the self test uses its own names)
static const char *state_file_name(const searchData &sd, bool a){
	if(sd.test) return a ? TEST_STATE_FILENAME_A : TEST_STATE_FILENAME_B;
	return a ? STATE_FILENAME_A : STATE_FILENAME_B;
}

// Binary checkpoint files with a damage check (state_sum).  Writes the checkpoint to the state file
// not written last time (A and B alternate, so a write cut short leaves the other, older one).
// Returns false if it could not be written: the program goes on, and BOINC is not told that a
// checkpoint was completed.
bool write_state( workStatus & st, searchData & sd ){

	st.state_sum = state_sum(st);

	const char *name = state_file_name(sd, sd.write_state_a_next);
	FILE *out = my_fopen(name, "wb");
	if(out == NULL){
		fprintf(stderr,"Warning: cannot open the checkpoint file %s, continuing\n", name);
		printf("Warning: cannot open the checkpoint file %s, continuing\n", name);
		return false;
	}
	// synced to the disk before it is relied on: the next checkpoint overwrites the other file
	bool ok = fwrite(&st, sizeof(workStatus), 1, out) == 1;
	if(!sync_and_close_file(out)) ok = false;
	if(!ok){
		fprintf(stderr,"Warning: cannot write the checkpoint file %s, continuing\n", name);
		printf("Warning: cannot write the checkpoint file %s, continuing\n", name);
		return false;
	}
	sd.write_state_a_next = !sd.write_state_a_next;		// write the other state file next time
	return true;
}

int read_state( workStatus & st, searchData & sd ){

	workStatus stat_a, stat_b;
	bool good_state_a = load_state(state_file_name(sd, true), stat_a, st, sd.terms);
	bool good_state_b = load_state(state_file_name(sd, false), stat_b, st, sd.terms);

        // If both state files are OK, check which is the most recent
	if (good_state_a && good_state_b)
	{
		if (stat_a.p > stat_b.p)
			good_state_b = false;
		else
			good_state_a = false;
	}

        // Use data from the most recent state file
	if (good_state_a && !good_state_b)
	{
		memcpy(&st, &stat_a, sizeof(workStatus));
		sd.write_state_a_next = false;
		msg("Resuming from checkpoint %s\n", state_file_name(sd, true));
		return 1;
	}
        if (good_state_b && !good_state_a)
        {
		memcpy(&st, &stat_b, sizeof(workStatus));
		sd.write_state_a_next = true;
		msg("Resuming from checkpoint %s\n", state_file_name(sd, false));
		return 1;
        }

	// If we got here, neither state file was good
	return 0;
}

void checkpoint( workStatus & st, searchData & sd ){
	if(sd.test) return;		// the self test runs many small sieves: no state files, no trickles
	handle_trickle_up( st );
	if( write_state( st, sd ) ){
		if(boinc_is_standalone()) msg_out("Checkpoint at p = %" PRIu64 "\n", st.p);
		boinc_checkpoint_completed();
	}
}

// sleep CPU thread while waiting on the specified event to complete in the command queue

// Sleep in 1 ms steps until the event completes, then release it.  An event that ends with an error
// (a negative execution status, e.g. a kernel that faulted) stops the program with an error.
static void wait_for_event(cl_event event){
#ifndef _WIN32
	struct timespec sleep_time;
	sleep_time.tv_sec  = 0;
	sleep_time.tv_nsec = 1000000;	// 1ms
#endif
	while(true){
#ifdef _WIN32
		Sleep(1);
#else
		nanosleep(&sleep_time, NULL);
#endif
		cl_int info = CL_QUEUED;
		const cl_int err = clGetEventInfo(event, CL_EVENT_COMMAND_EXECUTION_STATUS, sizeof(cl_int), &info, NULL);
		if(err != CL_SUCCESS) ocl_fail("clGetEventInfo", err);
		if(info < 0){
			clReleaseEvent(event);
			ocl_fail("a GPU command", info);	// the negative execution status is an OpenCL error code
		}
		if(info == CL_COMPLETE){
			const cl_int rerr = clReleaseEvent(event);
			if(rerr != CL_SUCCESS) ocl_fail("clReleaseEvent", rerr);
			return;
		}
	}
}

void waitOnEvent(oclDevice hardware, cl_event event)
{
	boinc_begin_critical_section();
	const cl_int err = clFlush(hardware.queue);
	if(err != CL_SUCCESS) ocl_fail("clFlush", err);
	wait_for_event(event);
	boinc_end_critical_section();
}

// wait until every command queued so far has completed
void sleepCPU(oclDevice hardware){

	cl_event kernelsDone;
	cl_int err;

	boinc_begin_critical_section();

	// OpenCL v2.0
/*
	err = clEnqueueMarkerWithWaitList( hardware.queue, 0, NULL, &kernelsDone);
*/
	err = clEnqueueMarker( hardware.queue, &kernelsDone);
	if(err != CL_SUCCESS) ocl_fail("clEnqueueMarker", err);

	err = clFlush(hardware.queue);
	if(err != CL_SUCCESS) ocl_fail("clFlush", err);

	wait_for_event(kernelsDone);

	boinc_end_critical_section();
}



// find mod 30 wheel index based on starting N
// this is used by gpu threads to iterate over the number line
// start is rounded up to the next N coprime to 30, index is the getsegprimes wheel[] position of N.
// wheel[] = {4, 2, 4, 2, 4, 6, 2, 6} (x2 in the kernel) steps from residues 7, 11, 13, 17, 19, 23, 29, 1.
// The table and its use stay inside this function: a CPU test script (not part of this source)
// extracts it with sed.
void findWheelOffset(uint64_t & start, int32_t & index){

	// for each start % 30: {distance to the next residue coprime to 30, wheel index of that residue}
	static const uint8_t next[30][2] = {
		{1,7}, {0,7}, {5,0}, {4,0}, {3,0}, {2,0}, {1,0}, {0,0}, {3,1}, {2,1},
		{1,1}, {0,1}, {1,2}, {0,2}, {3,3}, {2,3}, {1,3}, {0,3}, {1,4}, {0,4},
		{3,5}, {2,5}, {1,5}, {0,5}, {5,6}, {4,6}, {3,6}, {2,6}, {1,6}, {0,6},
	};

	const uint32_t r = (uint32_t)(start % 30);
	const uint64_t N = start + next[r][0];

	// overflow: no N coprime to 30 at or above start (start > 2^64-3).  Clamp to the top so the
	// kernel's P < end loop runs zero times instead of sieving from a wrapped low start.
	if(N < start){
		start = UINT64_MAX;
		index = 0;
		return;
	}

	start = N;
	index = next[r][1];

}


// sort by prime, then k, then n.  A strict ordering (0 for equal elements) as qsort requires,
// so the factor file order is deterministic.
int factorcompare(const void *a, const void *b) {
	const factor *A = (const factor *)a;
	const factor *B = (const factor *)b;
	if(A->p != B->p) return (A->p < B->p) ? -1 : 1;
	if(A->k != B->k) return (A->k < B->k) ? -1 : 1;
	if(A->n != B->n) return (A->n < B->n) ? -1 : 1;
	return 0;
}


// sort by term (k, n), then by prime
int factorcompare_term(const void *a, const void *b) {
	const factor *A = (const factor *)a;
	const factor *B = (const factor *)b;
	if(A->k != B->k) return (A->k < B->k) ? -1 : 1;
	if(A->n != B->n) return (A->n < B->n) ? -1 : 1;
	if(A->p != B->p) return (A->p < B->p) ? -1 : 1;
	return 0;
}

// What one read of the GPU results (getResults) found, for sizing the next interval
struct drainInfo {
	bool overflow;		// the factor array overflowed: st.p went back to the segment that overflowed
	uint32_t factors;	// factors the GPU stored in the segments kept
	uint64_t primes;	// primes in the segments kept
	uint32_t segments;	// segments kept
};

// Read the results since the last clearresult from the GPU (the queue must be empty): the prime
// count, checksum and factors, which are verified and appended to the factor file.  With
// do_checkpoint the checkpoint file is written too; without it, the factor lines are ahead of the
// checkpoint, as when the program stops between the two (they are removed on resume, and found
// again).
// After a factor array overflow only the segments before the one that overflowed are kept: their
// factors, prime count and checksum, from the rollback point clearn recorded at the start of that
// segment, and st.p goes back to its first p.  clearfactors removed none of the factors from that
// segment on, so the GPU bitmap is as it was at its start, and sieving again from there gives the
// same factors and checksum.
void getResults( progData & pd, workStatus & st, searchData & sd, oclDevice hardware, cl_uint *h_primecount,
		 bool do_checkpoint, drainInfo &di ){

	status_clear();


	// copy total prime count and the GPU's work checksum to host memory, non-blocking
	cl_ulong h_sum;
	ocl_read(hardware, pd.d_sum, sizeof(cl_ulong), &h_sum, false);
	cl_uint h_check[2];
	ocl_read(hardware, pd.d_check, 2*sizeof(cl_uint), h_check, false);

	// copy prime count to host memory, blocking
	ocl_read(hardware, pd.d_primecount, PRIMECOUNT_WORDS*sizeof(cl_uint), h_primecount);

	uint32_t numfactors = h_primecount[2];
	di.overflow = (h_primecount[9] != 0);
	di.segments = h_primecount[10];
	if(di.overflow){
		// keep the segments before the one that overflowed, from the rollback point
		const uint64_t seg_p = ((uint64_t)h_primecount[12] << 32) | h_primecount[11];
		if(di.segments == 0 || seg_p < st.pmin || seg_p >= st.p){
			fprintf(stderr,"Error: invalid factor array rollback point from the GPU\n");
			printf("Error: invalid factor array rollback point from the GPU\n");
			exit(EXIT_FAILURE);
		}
		--di.segments;
		st.p = seg_p;
		numfactors = h_primecount[5];
		h_sum = ((uint64_t)h_primecount[15] << 32) | h_primecount[14];
		h_primecount[6] = h_primecount[13];
		h_check[0] = h_primecount[16];
		h_check[1] = h_primecount[17];
	}
	di.factors = numfactors;
	di.primes = h_sum;

	st.primecount += h_sum;
	st.dupcount += h_primecount[6];
	st.checksum += ((uint64_t)h_check[1] << 32) | h_check[0];	// primes, K'^E, baby and giant steps of the segments kept

	// target pool: peak use (setuprecord).  A prime that did not fit got no BSGS record.
	if(h_primecount[8] > sd.tpool){
		fprintf(stderr,"Error: GPU target pool overflow (%u entries needed, %" PRIu64 " allocated): increase TPOOL_MARGIN\n", h_primecount[8], sd.tpool);
		printf("Error: GPU target pool overflow (%u entries needed, %" PRIu64 " allocated): increase TPOOL_MARGIN\n", h_primecount[8], sd.tpool);
		exit(EXIT_FAILURE);
	}

	// largest kernel prime count.  used to check array bounds.
	if(h_primecount[1] > sd.psize){
		fprintf(stderr,"Error: GPU prime array overflow\n");
		printf("Error: GPU prime array overflow\n");
		exit(EXIT_FAILURE);
	}

	if(numfactors){

		// used to check array bounds
		if(numfactors > sd.numresults){
			fprintf(stderr,"Error: factor buffer overflow (%u factors)\n", numfactors);
			printf("Error: factor buffer overflow (%u factors)\n", numfactors);
			exit(EXIT_FAILURE);
		}

		factor * h_factor = (factor *)malloc(numfactors * sizeof(factor));
		if( h_factor == NULL ){
			fprintf(stderr,"Error: out of memory (h_factor)\n");
			printf("Error: out of memory (h_factor)\n");
			exit(EXIT_FAILURE);
		}

		// copy factors to host memory, blocking
		ocl_read(hardware, pd.d_factor, numfactors * sizeof(factor), h_factor);

		// Every prime of a segment that divides a remaining term reports it, so a term can have
		// several factors here.  Sort by term, then prime, and keep the smallest verified factor.
		if(numfactors > 1){
			qsort(h_factor, numfactors, sizeof(factor), factorcompare_term);
		}


		uint32_t largercount = 0;
		uint32_t nkeep = 0;
		for(uint32_t i=0; i<numfactors; ++i){
			// Check the record before using it: a GPU fault or a bug could give any p, k and n.  The
			// same checks as for the factor file on resume (read_factors_file_update_bitmap): p in the
			// range searched so far and odd (verify_factor's Montgomery arithmetic needs an odd p > 0),
			// a k and n of the input (k == INT32_MIN has no -k), the term still a candidate (in the
			// input, and not factored at an earlier checkpoint), and p dividing it.
			const factor f = h_factor[i];
			const char *bad = NULL;
			if(f.p < st.pmin || f.p >= st.p) bad = "p outside the range searched";
			else if(!(f.p & 1)) bad = "p is even";
			else if(f.k == 0 || f.k == INT32_MIN || f.n < 1) bad = "k or n out of range";
			else if(!factor_can_be_used(sd, st, (uint32_t)((f.k < 0) ? -f.k : f.k), (f.k < 0) ? '-' : '+', (uint32_t)f.n))
				bad = "the term is not a candidate of the input file";
			uint64_t fp = f.p;
			uint32_t fn = (uint32_t)f.n;
			uint32_t fk = (f.k < 0) ? (uint32_t)(-(int64_t)f.k) : (uint32_t)f.k;
			int32_t fc = (f.k < 0) ? -1 : 1;
			int32_t vres = bad ? 0 : verify_factor( fp, fk, fn, fc, st.base);
			if( !bad && !vres ) bad = "p does not divide the term";
			if( bad ){
				fprintf(stderr,"Error: invalid factor from the GPU (%s): %" PRIu64 " | %u*%u^%d%+d (a GPU error or a program bug)\n", bad, fp, fk, st.base, f.n, fc);
				printf("Error: invalid factor from the GPU (%s): %" PRIu64 " | %u*%u^%d%+d (a GPU error or a program bug)\n", bad, fp, fk, st.base, f.n, fc);
				exit(EXIT_FAILURE);
			}
			else if( nkeep && h_factor[nkeep-1].k == h_factor[i].k && h_factor[nkeep-1].n == h_factor[i].n ){
				++largercount;		// same term, larger factor
			}
			// p is the term itself, so it is not a factor and is not reported.  there are two possibilites:
			// 1) p is prime: the term is prime and stays in the file.  No other prime in the range
			// divides it, so the GPU removing it from its bitmap (clearfactors) changes no later
			// result, and a resumed run, whose bitmap still has it, gives the same factors and checksum.
			// 2) p is a base 2 pseudoprime (the sieve moduli are base 2 strong probable primes): the
			// term is composite and its prime factors are below p.  One in the range would come first
			// for the term (found in this segment; one found in an earlier segment removed the term
			// from the GPU bitmap), so p is counted above as a larger factor.  Here the term has no
			// prime factor in the range searched and stays in the file.
			else if( vres == -1){
				msg("%u*%u^%u%+d = %" PRIu64 " not a factor\n", fk, st.base, fn, fc, fp);
			}
			else{
				h_factor[nkeep++] = h_factor[i];
			}
		}
		st.dupcount += largercount;

		// report in prime order
		if(nkeep > 1){
			qsort(h_factor, nkeep, sizeof(factor), factorcompare);
		}

		FILE * resfile = NULL;
		for(uint32_t i=0; i<nkeep; ++i){
			uint64_t fp = h_factor[i].p;
			uint32_t fn = h_factor[i].n;
			uint32_t fk = (h_factor[i].k < 0) ? -h_factor[i].k : h_factor[i].k;
			int32_t fc = (h_factor[i].k < 0) ? -1 : 1;
			{
				++st.factorcount;
				// keep the host bitmap in step with the GPU's: a term factored here is no candidate
				// at a later checkpoint (the check above), as on resume
				mark_factor_used(sd, st, fk, (fc < 0) ? '-' : '+', fn);
				if(resfile == NULL){
					resfile = my_fopen(sd.factor_file,"a");
					if( resfile == NULL ){
						fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
						printf("Error: cannot open %s\n",sd.factor_file);
						exit(EXIT_FAILURE);
					}
				}
				if( fprintf( resfile, "%" PRIu64 " | %u*%u^%u%+d\n", fp, fk, st.base, fn, fc) < 0 ){
					fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
					printf("Error: cannot write to %s\n",sd.factor_file);
					exit(EXIT_FAILURE);
				}
				// add the factor to checksum
				st.checksum += checksum_factor(fp, fk, fn, fc);
			}
		}

		// fclose flushes the buffered factor lines: a failure means they may not be in the file, and the
		// count and checksum already include them, so stop before checkpoint() records them as written.
		// The lines are synced to the disk first: the checkpoint written next counts them.
		if(resfile != NULL && !sync_and_close_file(resfile)){
			fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
			printf("Error: cannot write to %s\n",sd.factor_file);
			exit(EXIT_FAILURE);
		}
		free(h_factor);

	}

	if(do_checkpoint) checkpoint(st, sd);
}


bool is_perfect_power(uint64_t b, uint32_t *base) {
	for(uint64_t a = 2; a * a <= b; ++a) {
		uint64_t p = a * a;
		while (p < b){
			p *= a;
		}
		if (p == b){
			*base = (uint32_t)a;
			return true;
		}
	}
	return false;
}


void setupSearch(workStatus & st, searchData & sd){

	uint32_t basepow;
	if( is_perfect_power(st.base, &basepow) ){
		printf("Error: base %u is a perfect power of %u\n", st.base, basepow);
		fprintf(stderr, "Error: base %u is a perfect power of %u\n", st.base, basepow);
		exit(EXIT_FAILURE);
	}

	if(!st.pmin || !st.pmax){
		printf("Error: -p and -P are required (use -h for help)\n");
		fprintf(stderr, "Error: -p and -P are required\n");
		exit(EXIT_FAILURE);
	}

	if(st.pmin > st.pmax){
		printf("Error: -p must not be greater than -P (use -h for help)\n");
		fprintf(stderr, "Error: -p must not be greater than -P\n");
		exit(EXIT_FAILURE);
	}

	st.p = st.pmin;

	// The range is pmin <= p <= pmax.  The search loops run to st.pmax exclusive,
	// so st.pmax is the user's P + 1 and the messages print the user's P.  P = 2^64-1 is not
	// prime (it is divisible by 3), so it needs no increment.
	sd.pmax_user = st.pmax;
	if(st.pmax < UINT64_MAX) ++st.pmax;


	// Expected terms with a factor in [pmin, pmax]: a term with no
	// factor below pmin has one in the range with probability about 1 - log(pmin)/log(pmax)
	// (Mertens' theorem).  Assumes the file was sieved to about pmin.
	const double expected = (double)sd.terms * (1.0 - log((double)st.pmin) / log((double)sd.pmax_user));

	msg("\nInput\n");
	msg("  File               %s\n", sd.input_file);
	msg("  Sequences          %d, base %u\n", st.kcount, st.base);
	msg("  Terms              %" PRIu64 "\n", sd.terms);
	msg("  n range            %u to %u\n", sd.file_nmin, st.nmax);
	msg("  p range            %" PRIu64 " to %" PRIu64 "\n", st.pmin, sd.pmax_user);
	msg("  Expected factors   %.2f\n", expected);
	msg("  Factor file        %s%s\n", sd.factor_file, sd.write_checksum ? " (with the checksum line)" : "");

}

// logarithmic integral li(x) = gamma + ln ln x + sum_{n>=1} (ln x)^n / (n * n!)
static double log_integral(double x){
	const double L = log(x);
	double sum = 0, term_pow = 1;
	for(int n = 1; n < 400; ++n){
		term_pow *= L / n;			// (ln x)^n / n!
		const double term = term_pow / n;
		sum += term;
		if(term < 1e-17 * sum) break;
	}
	return 0.5772156649015329 + log(L) + sum;
}

// Expected number of primes in [a, a+r).  For a short interval (r < a/8) integrate 1/ln t
// directly with Simpson's rule; li(a+r) - li(a) would lose precision to cancellation when a is
// large (li(2^64) is about 4e17).  For small a use the li difference.
static double expected_primes(double a, double r){
	if(r < a / 8){
		return r / 6.0 * (1.0/log(a) + 4.0/log(a + r/2) + 1.0/log(a + r));
	}
	return log_integral(a + r) - log_integral(a);
}

// Length of a segment starting at p that holds about target_primes primes.
// Checked against actual prime counts from p = 3 to 1.8e19: within 0.6% of the target, and
// segment to segment variation was at most 1.2% over 8400 consecutive segments.
uint64_t segment_range(uint64_t p, uint32_t target_primes){
	const double a = (p < 3) ? 3.0 : (double)p;
	double r = target_primes * log(a);
	for(int i = 0; i < 30; ++i){
		const double next = r * target_primes / expected_primes(a, r);
		const bool done = fabs(next - r) < 0.5;
		r = next;
		if(done) break;
	}
	// limit kernel global size: getsegprimes uses 32-bit offsets, 60 numbers per work-item
	if(r > 4294900000.0) r = 4294900000.0;
	if(r < 60.0) r = 60.0;
	return (uint64_t)r;
}

// Size the per-segment arrays: PRIMES_PER_CU primes per compute unit in each segment (one launch
// of each kernel).  The segment length is recomputed for every segment with
// segment_range(), so each segment holds about range_primes primes for the whole run, and
// the prime arrays only need a small margin: 5% (estimate error + variation) + 256 (small primes,
// base 2 pseudoprimes).  getsegprimes/addsmallprimes never write past psize; an overflow is
// still counted and reported by the check in getResults().
void profileGPU(progData & pd, workStatus & st, searchData & sd, oclDevice hardware){

	sd.range_primes = sd.seg_primes ? sd.seg_primes : sd.computeunits * PRIMES_PER_CU;

	uint64_t mem_size = (uint64_t)ceil(1.05 * (double)sd.range_primes) + 256;
	if(mem_size > UINT32_MAX){
		fprintf(stderr, "Error: prime array too large\n");
                printf( "Error: prime array too large\n" );
		exit(EXIT_FAILURE);
	}
	sd.psize = mem_size;
	sd.range = segment_range(st.p, sd.range_primes);	// first segment, recomputed every segment

	//printf("primes per segment: %u  prime array size: %u  first segment range: %u\n", sd.range_primes, sd.psize, sd.range);
}


// Writes the end of the factor file: "no factors" if there are none, then the checksum line if
// -checksum is given.  Safe to run again: a resumed run that finds the work unit complete calls it too (the
// program may have stopped between the last checkpoint and this), and it writes nothing that the
// file already ends with.
void finalizeResults( workStatus & st, searchData & sd ){

	char line[256];
	char last[256] = "";
	uint64_t lc = 0;
	FILE * resfile;

	char checksum_line[32];
	snprintf(checksum_line, sizeof(checksum_line), "%016" PRIX64, st.checksum);

	// count the lines and keep the last one
	resfile = my_fopen(sd.factor_file,"r");
	if(resfile == NULL && st.factorcount){
		fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
		printf("Error: cannot open %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
	if(resfile != NULL){
		while(fgets(line, sizeof(line), resfile) != NULL) {
			++lc;
			line[strcspn(line, "\r\n")] = 0;
			strcpy(last, line);
		}
		const bool read_error = ferror(resfile);	// fgets returns NULL at the end and on an error
		fclose(resfile);
		if(read_error){
			fprintf(stderr,"Error: cannot read %s\n",sd.factor_file);
			printf("Error: cannot read %s\n",sd.factor_file);
			exit(EXIT_FAILURE);
		}
	}

	if(strcmp(last, checksum_line) == 0) return;		// already finalized
	const bool need_no_factors = !st.factorcount && strcmp(last, "no factors") != 0;
	if(!need_no_factors && !sd.write_checksum) return;	// nothing to write

	if(st.factorcount){
		// check result file has at least as many lines as the factor count
		if(lc < st.factorcount){
			fprintf(stderr,"Error: %s has fewer factors than the checkpoint records\n",sd.factor_file);
			printf("Error: %s has fewer factors than the checkpoint records\n",sd.factor_file);
			exit(EXIT_FAILURE);
		}
	}

	// print checksum
	resfile = my_fopen(sd.factor_file,"a");

	if(resfile == NULL){
		fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
		printf("Error: cannot open %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}

	// with -checksum the last line is the work checksum (see README, Checksum): just the 64-bit value in hex, so two
	// results for the same work unit can be compared directly
	if(need_no_factors){
		if( fprintf( resfile, "no factors\n" ) < 0 ){
			fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
			printf("Error: cannot write to %s\n",sd.factor_file);
			exit(EXIT_FAILURE);
		}
	}
	if( sd.write_checksum && fprintf( resfile, "%s\n", checksum_line ) < 0 ){
		fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
		printf("Error: cannot write to %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
	// fclose flushes the "no factors" and checksum lines: a failure means the result file may be incomplete
	if( !sync_and_close_file(resfile) ){
		fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
		printf("Error: cannot write to %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
}

// Strict decimal number: one or more digits, no sign or space, below 2^64.  Returns the position
// after the digits, or NULL (no digit, or too large).
static const char *parse_u64_strict(const char *s, uint64_t *out){
	if(*s < '0' || *s > '9') return NULL;
	uint64_t v = 0;
	while(*s >= '0' && *s <= '9'){
		const uint64_t digit = (uint64_t)(*s++ - '0');
		if(v > (UINT64_MAX - digit) / 10) return NULL;
		v = v * 10 + digit;
	}
	*out = v;
	return s;
}

// One factor line as getResults writes it, "p | k*b^n+1" or "p | k*b^n-1", ending in "\n" (or
// "\r\n").  Returns false for anything else, including a line without its newline.
static bool parse_factor_line(const char *line, uint64_t *p, uint64_t *k, uint64_t *b, uint64_t *n, char *sign){
	const char *s = parse_u64_strict(line, p);
	if(!s) return false;
	while(*s == ' ') ++s;
	if(*s++ != '|') return false;
	while(*s == ' ') ++s;
	if(!(s = parse_u64_strict(s, k)) || *s++ != '*') return false;
	if(!(s = parse_u64_strict(s, b)) || *s++ != '^') return false;
	if(!(s = parse_u64_strict(s, n))) return false;
	if(*s != '+' && *s != '-') return false;
	*sign = *s++;
	if(*s++ != '1') return false;
	if(*s == '\r') ++s;
	return s[0] == '\n' && s[1] == '\0';
}

// Cut the factor file to its first 'size' bytes, in place.  The lines kept are not rewritten, so
// an interruption (power loss, BOINC stopping the task) cannot lose them.
static void truncate_factor_file(const searchData &sd, uint64_t size){
	FILE *f = my_fopen(sd.factor_file, "r+b");
	bool ok = (f != NULL);
	if(ok){
#ifdef _WIN32
		ok = _chsize_s(_fileno(f), (__int64)size) == 0;
#else
		ok = ftruncate(fileno(f), (off_t)size) == 0;
#endif
		if(fclose(f) != 0) ok = false;
	}
	if(!ok){
		fprintf(stderr,"Error: cannot write to %s\n",sd.factor_file);
		printf("Error: cannot write to %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
}

// Resume: check the factor file against the checkpoint and remove the factored terms from the bitmap.
// Runs for every resumed checkpoint, also one of a complete work unit, before anything is written.
void read_factors_file_update_bitmap(searchData &sd, workStatus &st){

	FILE *fp = my_fopen(sd.factor_file, "rb");		// binary: the offsets below are byte counts
	if (fp == NULL) {
		fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
		printf("Error: cannot open %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}

	// The first st.factorcount lines are the factors up to the checkpoint.  Each must be a factor of
	// a term of this input, found before the checkpoint: p in [pmin, st.p), odd, dividing k*b^n+c,
	// and its term still a candidate (this run writes each term at most once, its smallest factor).
	// Otherwise a damaged line would remove the wrong term from the bitmap.
	char line[512];
	uint64_t line_number = 0;
	uint64_t factors_end = 0;	// byte offset after the last checkpointed factor line

	while(line_number < st.factorcount && fgets(line, sizeof(line), fp) != NULL) {
		line_number++;

		uint64_t p, k, b, n;
		char sign;
		const char *bad = NULL;
		if(!parse_factor_line(line, &p, &k, &b, &n, &sign) || b != st.base) bad = "not a factor line of this work unit";
		else if(k < 1 || k > INT32_MAX || n < 1 || n > INT32_MAX) bad = "k or n out of range";
		else if(!factor_can_be_used(sd, st, (uint32_t)k, sign, (uint32_t)n)) bad = "the term is not a candidate of the input file (or is listed twice)";
		else if(p < st.pmin || p >= st.p) bad = "p outside the range searched before the checkpoint";
		else if(!(p & 1)) bad = "p is even";
		else
		{
			int32_t vres = verify_factor(p, k, (uint32_t)n, (sign == '+') ? 1 : -1, st.base);
			if(!vres) bad = "p does not divide the term";
			else if(vres < 0) bad = "p is the term itself, not a factor";
		}
		if(bad){
			fclose(fp);
			const size_t len = strlen(line);
			const char *nl = (len && line[len-1] == '\n') ? "" : "\n";
			fprintf(stderr, "Error: invalid factor on line %" PRIu64 " of the factor file (%s): %s%s", line_number, bad, line, nl);
			printf("Error: invalid factor on line %" PRIu64 " of the factor file (%s): %s%s", line_number, bad, line, nl);
			exit(EXIT_FAILURE);
		}

		mark_factor_used(sd, st, (uint32_t)k, sign, (uint32_t)n);
		factors_end += strlen(line);
	}

	if(ferror(fp)){		// fgets returns NULL at the end and on an error
		fclose(fp);
		fprintf(stderr,"Error: cannot read %s\n",sd.factor_file);
		printf("Error: cannot read %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
	if(line_number < st.factorcount){
		fclose(fp);
		fprintf(stderr,"Error: %s has fewer factors than the checkpoint records\n",sd.factor_file);
		printf("Error: %s has fewer factors than the checkpoint records\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}

	// What follows the checkpointed factors.  For a running work unit, factor lines written after the
	// checkpoint (the program stopped between writing factors and writing the checkpoint): they are
	// removed, and the sieve from the checkpoint finds and writes them again, so the factor file, the
	// factor count and the checksum stay in step.  For a complete work unit the only valid lines are
	// the ones finalizeResults writes, "no factors" (if there are none) and then the checksum: those
	// are kept, anything else (a partly written last line) is removed and finalizeResults writes them.
	bool keep_tail = true;
	if(st.p == st.pmax){
		char checksum_line[32];
		snprintf(checksum_line, sizeof(checksum_line), "%016" PRIX64, st.checksum);
		int expect = st.factorcount ? 1 : 0;		// 0: "no factors" or the end, 1: the checksum or the end, 2: the end
		while(keep_tail && fgets(line, sizeof(line), fp) != NULL){
			const size_t len = strlen(line);
			if(!len || line[len-1] != '\n'){ keep_tail = false; break; }	// partly written line
			line[strcspn(line, "\r\n")] = 0;
			if(expect == 0 && strcmp(line, "no factors") == 0) expect = 1;
			else if(expect == 1 && strcmp(line, checksum_line) == 0) expect = 2;
			else keep_tail = false;
		}
	}
	else{
		keep_tail = (fgets(line, sizeof(line), fp) == NULL);
	}
	if(ferror(fp)){
		fclose(fp);
		fprintf(stderr,"Error: cannot read %s\n",sd.factor_file);
		printf("Error: cannot read %s\n",sd.factor_file);
		exit(EXIT_FAILURE);
	}
	fclose(fp);

	if(!keep_tail){
		truncate_factor_file(sd, factors_end);
		msg("Removed the lines after the checkpointed factors from %s\n", sd.factor_file);
	}

	msg("Removed %" PRIu64 " factored terms listed in %s\n", line_number, sd.factor_file);
}

// Generates a string like "__constant int name[N] = {a,b,c,...};\n"
char* generate_constant_array_string(const int *arr, size_t n, const char *name) {
    // estimate needed buffer size: each number ~11 chars, plus commas/braces, plus header
    size_t buf_size = n * 12 + 128;
    char *buf = (char *)malloc(buf_size);
    if (!buf) return NULL;

    // start with __constant declaration
    int offset = snprintf(buf, buf_size, "__constant int %s[%zu] = {", name, n);

    for (size_t i = 0; i < n; i++) {
        offset += snprintf(buf + offset, buf_size - offset, "%d%s", arr[i], (i < n - 1) ? "," : "");
    }

    offset += snprintf(buf + offset, buf_size - offset, "};\n");

    return buf;
}



static uint32_t round_down_pow2(uint32_t x){
	uint32_t r = 1;
	while((r << 1) <= x) r <<= 1;
	return r;
}

void build_giant_kernels(progData & pd, oclDevice hardware, workStatus & st, searchData & sd, char *klist, char *divoff, char *lsym, char *comps){

	// Hash table: NB buckets of 4 x 16 bit fingerprints in local memory (8 bytes per bucket),
	// 16 bit baby step index per slot in global memory.
	// Baby steps per prime (m) come from the fixed plan (setuprecord), up to PLAN_MAXM, so the table
	// always has PLAN_MAXM/2 buckets (50% load).  A device that cannot hold it cannot run the plan:
	// the checksum needs every device to compute the same baby and giant steps (see README, Checksum).
	// Lookups probe until a bucket with an empty lane: at 50% load the slowest of 32 lanes reads about 3.
	sd.nb = PLAN_MAXM / 2;
	static_assert(PLAN_MAXM / 2 <= MAX_BUCKETS, "the plan's hash table must fit MAX_BUCKETS (16-bit baby step indexes)");

	char cldef[512];
	int total_len = strlen(giant_cl) + strlen(klist) + 1;
	char *src_str = (char *)malloc(total_len);
	snprintf(src_str, total_len, "%s%s", klist, giant_cl);
	snprintf(cldef, sizeof(cldef), "-DNB=%u -DKCOUNT=%d -DNMIN=%uu -DNMAX=%uu -DWORDS_PER_SEQ=%u -DNUMRESULTS=%uu",
		sd.nb, st.kcount, st.nmin, st.nmax, (uint32_t)sd.bitmap_words_per_sequence, sd.numresults);
	pd.giant = ocl_build(hardware, "giant", cldef, common_cl, src_str);
	{
		// sd.lmemsize is the device local memory capped at MAX_LOCAL_MEM (main.cpp)
		const uint64_t lm = ocl_kernel_local_mem(hardware, pd.giant);
		if(lm > sd.lmemsize){
			fprintf(stderr,"Error: the BSGS kernel needs %" PRIu64 " bytes of local memory (a %u bucket hash table), this device has %u\n", lm, sd.nb, sd.lmemsize);
			printf("Error: the BSGS kernel needs %" PRIu64 " bytes of local memory (a %u bucket hash table), this device has %u\n", lm, sd.nb, sd.lmemsize);
			exit(EXIT_FAILURE);
		}
	}
	pd.clearfactors = ocl_kernel(hardware, pd.giant, "clearfactors");	// the same program, not compiled again
	free(src_str);
	sd.maxm = PLAN_MAXM;

	// Giant kernel local size: the largest the driver allows for this kernel (CL_KERNEL_WORK_GROUP_SIZE),
	// lowered by the self test (run B).  Must be a power of 2, and the work-item start power tables need 2*LS <= NB.
	// The local size only changes how the plan is run, not the values computed (the plan is fixed).
	uint32_t ls = (uint32_t)pd.giant.local_size;
	if(sd.ls && sd.ls < ls) ls = sd.ls;
	ls = round_down_pow2(ls);
	while(2*ls > sd.nb) ls >>= 1;
	if(ls < 64){
		fprintf(stderr,"Error: this device cannot run the BSGS kernel with a work-group size of 64 or more\n");
		printf("Error: this device cannot run the BSGS kernel with a work-group size of 64 or more\n");
		exit(EXIT_FAILURE);
	}
	pd.giant.local_size = ls;
	sd.ls = ls;

	// setup kernels: setupprime (one work-item per prime), setupk (two prime and k pairs per work-item), setuprecord (per prime),
	// setuptargets (four prime and k pairs per work-item)
	// setuprecord plans m and M with the fixed PLAN_LS and PLAN_MAXM (subseq.h), not the giant kernel's local size
	snprintf(cldef, sizeof(cldef), "-DKCOUNT=%d -DTMAX=%u -DQSUB=%u -DNMIN=%uu -DNMAX=%uu -DBASE=%u -DPLAN_LS=%u -DPLAN_MAXM=%u -DCB=%u -DCG=%u -DCLSW=%u -DPSIZE=%u -DTPOOL=%uu",
		st.kcount, sd.tmax, sd.subseq_q, st.nmin, st.nmax, st.base, PLAN_LS, PLAN_MAXM, BABY_COST, GIANT_COST, cls_words, sd.psize, (uint32_t)sd.tpool);
	total_len = strlen(setup_cl) + strlen(klist) + strlen(divoff) + strlen(lsym) + strlen(comps) + 1;
	src_str = (char *)malloc(total_len);
	snprintf(src_str, total_len, "%s%s%s%s%s", klist, divoff, lsym, comps, setup_cl);
	// one compile of the setup program, its four kernels made from it
	pd.setupprime = ocl_build(hardware, "setupprime", cldef, common_cl, src_str);
	pd.setupk = ocl_kernel(hardware, pd.setupprime, "setupk");
	pd.setuprecord = ocl_kernel(hardware, pd.setupprime, "setuprecord");
	pd.setuptargets = ocl_kernel(hardware, pd.setupprime, "setuptargets");
	free(src_str);
	if(pd.setupprime.local_size > 256) pd.setupprime.local_size = 256;
	if(pd.setupk.local_size > 256) pd.setupk.local_size = 256;	// SETUPK_MAX_LS in kernels/setup.cl
	if(pd.setuprecord.local_size > 256) pd.setuprecord.local_size = 256;
	if(pd.setuptargets.local_size > 256) pd.setuptargets.local_size = 256;	// SETUPT_MAX_LS in kernels/setup.cl
}


// The n range buffer (d_bitmap: one bit per n of the range for every sequence) does not fit on the
// device: stop with an error that says why.  reason completes "...needs X MB and ...".
[[noreturn]] static void n_range_buffer_error(const workStatus &st, const searchData &sd, const char *reason){
	const double mb = (double)sd.bitmap_total_words * sizeof(uint32_t) / 1048576.0;
	char line[512];
	snprintf(line, sizeof(line), "Error: too many sequences for this GPU: the n range buffer for %d sequences, n %u to %u, "
		 "needs %.1f MB and %s.  Use fewer sequences or a shorter n range.\n", st.kcount, st.nmin, st.nmax, mb, reason);
	printf("%s", line);
	fprintf(stderr, "%s", line);
	exit(EXIT_FAILURE);
}

void cl_sieve( oclDevice hardware, workStatus & st, searchData & sd ){

	progData pd = {};

	// read ABCD file
	if(sd.input_file != NULL){
		read_input(st,sd);
	}
	else{
		printf("Error: no input file (use -i, or -h for help)\n");
		fprintf(stderr, "Error: no input file (use -i, or -h for help)\n");
		exit(EXIT_FAILURE);
	}

	// the n range buffer must fit in one allocation: checked here, before the Q model and the kernel
	// builds, and again when it is allocated
	if((uint64_t)sd.bitmap_total_words * sizeof(uint32_t) > sd.maxalloc){
		char reason[128];
		snprintf(reason, sizeof(reason), "the GPU's largest allocation is %" PRIu64 " MB", sd.maxalloc >> 20);
		n_range_buffer_error(st, sd, reason);
	}

	// default factor file name when -f is not given
	if(sd.factor_file == NULL){
		sd.factor_file = "psp_sr2sieve.out";
	}

	// The factor file is emptied when a run starts and the checkpoint files are overwritten, so none
	// of them may be the input file, and the factor file may not be a checkpoint file.
	{
		const char *ckpt[2] = { state_file_name(sd, true), state_file_name(sd, false) };
		const char *clash = NULL;
		if(same_file(sd.input_file, sd.factor_file)) clash = "the input file (-i) and the factor file (-f) are the same file";
		for(int i = 0; i < 2 && !clash; ++i){
			if(same_file(sd.input_file, ckpt[i])) clash = "the input file (-i) is a checkpoint file";
			else if(same_file(sd.factor_file, ckpt[i])) clash = "the factor file (-f) is a checkpoint file";
		}
		if(clash){
			fprintf(stderr, "Error: %s\n", clash);
			printf("Error: %s\n", clash);
			exit(EXIT_FAILURE);
		}
	}

	// setup kernel parameters
	setupSearch(st,sd);

	// setup gpu work size
	profileGPU(pd,st,sd,hardware);

	// setup each k as part of a __constant kernel array
	char *klist = generate_constant_array_string(st.klist, st.kcount, "klist");

	// per k class density bitmaps mod divisors of 720
	uint32_t *h_cls = build_class_map(st.kcount, st.nmin, st.nmax, sd.bitmap, sd.bitmap_words_per_sequence);
	char *divoff = generate_constant_array_string(cls_divoff, CLS_MOD+1, "divoff");

	// per k quadratic character tables, used by setupk to skip K'^E powmods (see subseq.h)
	legendre_tables_t lsym_tables;
	build_legendre_tables(st.klist, st.kcount, &lsym_tables);
	char *lsym = legendre_table_constants(&lsym_tables, st.kcount);
	char *comps = component_constants();		// power residue component tables (subseq.h)

	// Subsequence modulus Q (see subseq.h).  The choice depends only on the input, -p and the program
	// (a fixed plan and an integer cost model), never on the device, so every computer that runs this
	// work unit uses the same Q and computes the same checksum.  The device's memory is fitted by the
	// segment size instead: segments do not change the checksum.
	{
		sd.subseq_q = choose_subseq_q(st.klist, st.kcount, st.base, st.nmin, st.nmax, st.pmin, h_cls,
					      sd.forced_q, &sd.tmax, &sd.mean_targets, boinc_is_standalone() && sd.verbose);
		if(sd.tmax < 1) sd.tmax = 1;

		// target pool: TPOOL_MARGIN * mean targets per prime, at most psize * TMAX (the worst case).
		// If the pool, the per (prime, k) records or the per-prime setup data would not fit one
		// allocation (or the pool 32-bit offsets), use fewer primes per segment.
		// psize * TMAX must also fit 32 bits: setuprecord takes pool blocks with a 32-bit atomic
		// counter (g_primecount[7], cleared every segment) and adds block sizes to it.  A prime has at
		// most TMAX targets (its subsequences of a k fall in distinct classes mod Q, and only classes
		// with terms count), so a segment's counter, and every sum setuprecord forms from it, stays
		// at most psize * TMAX even when the pool overflows.  That keeps the GPU on 32-bit atomics.
		// The self test starts at p = 3 with small segments, where the first segment's small primes
		// can need more than the mean: it gives the pool up to TEST_POOL entries more room.
		const double TEST_POOL = 32.0 * 1024 * 1024;
		auto pool_for = [&](uint64_t psize) -> double {
			const double worst = (double)psize * sd.tmax;
			double want = TPOOL_MARGIN * sd.mean_targets * (double)psize + 4096.0;
			if(sd.test) want = std::max(want, std::min(worst, TEST_POOL));
			return (sd.mean_targets > 0 && want < worst) ? want : worst;
		};
		const double max_pool = std::min((double)(sd.maxalloc / sizeof(kd)), (double)0xFFFFFF00ULL);
		uint64_t psize_limit = sd.maxalloc / ((uint64_t)st.kcount * sizeof(cl_uint2));
		psize_limit = std::min<uint64_t>(psize_limit, sd.maxalloc / sizeof(sinfo));
		psize_limit = std::min<uint64_t>(psize_limit, (uint64_t)UINT32_MAX / sd.tmax);	// pool counter
		if(pool_for(sd.psize) > max_pool || sd.psize > psize_limit){
			uint32_t rp = sd.range_primes;
			while(rp > 1024){
				rp = std::max<uint32_t>(1024, (uint32_t)(rp * 0.9));	// down to 1024, the limit in the error below
				const uint64_t ps = (uint64_t)ceil(1.05 * (double)rp) + 256;
				if(pool_for(ps) <= max_pool && ps <= psize_limit) break;
			}
			const uint64_t ps = (uint64_t)ceil(1.05 * (double)rp) + 256;
			if(pool_for(ps) > max_pool || ps > psize_limit){
				fprintf(stderr, "Error: Q=%u needs more than this device's largest allocation, even with 1024 primes per segment\n", sd.subseq_q);
				printf("Error: Q=%u needs more than this device's largest allocation, even with 1024 primes per segment\n", sd.subseq_q);
				exit(EXIT_FAILURE);
			}
			msg("Note: primes per segment lowered from %u to %u to fit the device's memory and the 32-bit target pool\n", sd.range_primes, rp);
			sd.range_primes = rp;
			sd.psize = (uint32_t)ps;
			sd.range = segment_range(st.p, sd.range_primes);
		}
		sd.tpool = (uint64_t)pool_for(sd.psize);
		msg("\nSetup\n");
		msg("  Subsequence Q      %u (%.2f BSGS targets per prime in the model, at most %u)\n", sd.subseq_q, sd.mean_targets, sd.tmax);
		msg("  Target pool        %" PRIu64 " entries (%.2f per prime)\n", sd.tpool, (double)sd.tpool / sd.psize);
	}

	// checkpoint identity: program version, Q and the input as read (no factor removed yet)
	st.version = CHECKPOINT_VERSION;
	st.subseq_q = sd.subseq_q;
	st.input_hash = input_hash(st, sd);

	// resume from checkpoint or start new sieve.  Only host data is needed, so this runs before the
	// kernels are compiled: a complete work unit finishes without compiling them.  The self test
	// starts every sieve from the beginning, except its resume test (run E), which resumes from a
	// checkpoint like a normal run.
	if( sd.test && !sd.test_resume ){
		// clear result file
		FILE * temp_file = my_fopen(sd.factor_file,"w");
		if (temp_file == NULL){
			fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
			printf("Error: cannot open %s\n",sd.factor_file);
			exit(EXIT_FAILURE);
		}
		fclose(temp_file);
	}
	else{
		// Resume from checkpoint if there is one
		if( read_state( st, sd ) ){
			msg("Resuming at p = %" PRIu64 "\n", st.p);
			sd.test_resumed_p = st.p;

			// check the factor file against the checkpoint and remove the factored terms from the
			// bitmap, also for a complete work unit, before its last lines are written
			read_factors_file_update_bitmap(sd, st);

			//trying to resume a finished workunit: make sure the factor file has its last lines
			//(the program may have stopped after the last checkpoint, before finalizeResults)
			if( st.p == st.pmax ){
				finalizeResults(st, sd);
				msg("\nThe work unit is already complete\n");
				msg("  Factors            %" PRIu64 "\n", st.factorcount);
				msg("  Primes             %" PRIu64 "\n", st.primecount);
				msg_out("  Checksum           %016" PRIX64 "\n", st.checksum);	// stdout only
				boinc_finish(EXIT_SUCCESS);
			}
		}
		// starting from beginning
		else{
			// clear result file
			FILE * temp_file = my_fopen(sd.factor_file,"w");
			if (temp_file == NULL){
				fprintf(stderr,"Error: cannot open %s\n",sd.factor_file);
				printf("Error: cannot open %s\n",sd.factor_file);
				exit(EXIT_FAILURE);
			}
			fclose(temp_file);

			// setup boinc trickle up... trickle 1 day after starting.
			st.last_trickle = (uint64_t)time(NULL);
		}
	}

	// need to increase factor buffer at low P.  Sized here, after resuming (st.p), because it is
	// compiled into the giant kernels as NUMRESULTS.  The self test sets the size it wants.
	if( st.p < UINT32_MAX && !sd.test ){
		sd.numresults *= 10;
	}
	uint64_t factor_bytes = sd.numresults * sizeof(factor);
	if( sd.maxalloc < factor_bytes ){
		sd.numresults = sd.maxalloc / sizeof(factor);
	}

	// build kernels
	build_giant_kernels(pd, hardware, st, sd, klist, divoff, lsym, comps);
	free(klist);
	free(divoff);
	free(lsym);
	free(comps);

        pd.clearn = ocl_build(hardware, "clearn", NULL, clearn_cl);
        pd.clearresult = ocl_build(hardware, "clearresult", NULL, clearresult_cl);
	char psize_def[64];
	snprintf(psize_def, sizeof(psize_def), "-DPSIZE=%u", sd.psize);
	char psize_ck_def[64];
	snprintf(psize_ck_def, sizeof(psize_ck_def), "-DPSIZE=%u -DCKOVERFLOW=1", sd.psize);
        pd.addsmallprimes = ocl_build(hardware, "addsmallprimes", psize_def, common_cl, addsmallprimes_cl);

	// getsegprimes' work-items run to about kernel_start + range + 256*60, with range from the
	// segment_range() of a full segment (at most 4294900000 < 2^32), even in the last segment, which
	// ends at pmax.  Without overflow checks the numbers would wrap past 2^64 if pmax were within
	// that of the top, so the checks are compiled in from 2^33 below it.
	if(st.pmax < UINT64_MAX - (1ull << 33)){
	        pd.getsegprimes = ocl_build(hardware, "getsegprimes", psize_def, common_cl, getsegprimes_cl);
	}
	else{
	       	pd.getsegprimes = ocl_build(hardware, "getsegprimes", psize_ck_def, common_cl, getsegprimes_cl);
	}

	// kernel has __attribute__ ((reqd_work_group_size(256, 1, 1)))
	// it's still possible the CL compiler picked a different size
	if(pd.getsegprimes.local_size != 256){
		pd.getsegprimes.local_size = 256;
		msg_err("Note: getsegprimes local size set to 256\n");
	}

	// Allocate mem
	// device -> host transfer arrays
        pd.d_factor = ocl_alloc(hardware, sd.numresults*sizeof(factor), CL_MEM_READ_WRITE, "d_factor");
	pd.d_primecount = ocl_alloc(hardware, PRIMECOUNT_WORDS*sizeof(cl_uint), CL_MEM_READ_WRITE, "d_primecount");
        pd.d_sum = ocl_alloc(hardware, sizeof(cl_ulong), CL_MEM_READ_WRITE, "d_sum");
        pd.d_check = ocl_alloc(hardware, 2*sizeof(cl_uint), CL_MEM_READ_WRITE, "d_check");
	cl_uint * h_primecount = (cl_uint*)malloc(PRIMECOUNT_WORDS * sizeof(cl_uint));
	if( h_primecount == NULL ){
		fprintf(stderr,"Error: out of memory (h_primecount)\n");
		printf("Error: out of memory (h_primecount)\n");
		exit(EXIT_FAILURE);
	}
	// device arrays
	// the n range buffer, allocated and written at once (blocking): a driver that only allocates a
	// buffer when it is first used reports the failure on the write
	{
		const size_t bytes = sd.bitmap_total_words * sizeof(cl_uint);
		cl_int err;
		pd.d_bitmap = clCreateBuffer(hardware.context, CL_MEM_READ_WRITE, bytes, NULL, &err);
		if(err == CL_SUCCESS) err = clEnqueueWriteBuffer(hardware.queue, pd.d_bitmap, CL_TRUE, 0, bytes, sd.bitmap, 0, NULL, NULL);
		if(err == CL_MEM_OBJECT_ALLOCATION_FAILURE || err == CL_OUT_OF_RESOURCES || err == CL_INVALID_BUFFER_SIZE
		   || err == CL_OUT_OF_HOST_MEMORY){
			char reason[128];
			snprintf(reason, sizeof(reason), "could not be allocated on the GPU (%s)", ocl_error_name(err));
			n_range_buffer_error(st, sd, reason);
		}
		ocl_check(err, "allocating and writing the GPU buffer d_bitmap");
	}
	pd.d_primes = ocl_alloc(hardware, sd.psize*sizeof(cl_ulong4), CL_MEM_READ_WRITE, "d_primes");
	pd.d_setup = ocl_alloc(hardware, (size_t)sd.psize*sizeof(sinfo), CL_MEM_READ_WRITE, "d_setup");
	pd.d_num_survivors = ocl_alloc(hardware, (size_t)sd.psize*sizeof(cl_uint), CL_MEM_READ_WRITE, "d_num_survivors");
	pd.d_prec = ocl_alloc(hardware, sd.psize*sizeof(prec), CL_MEM_READ_WRITE, "d_prec");
	pd.d_kd = ocl_alloc(hardware, (size_t)sd.tpool*sizeof(kd), CL_MEM_READ_WRITE, "d_kd");
	pd.d_kcnt = ocl_alloc(hardware, (size_t)sd.psize*st.kcount*sizeof(cl_uint2), CL_MEM_READ_WRITE, "d_kcnt");
	pd.d_tbase = ocl_alloc(hardware, (size_t)sd.psize*sizeof(cl_uint), CL_MEM_READ_WRITE, "d_tbase");
	pd.d_lsym = ocl_alloc(hardware, (size_t)(lsym_tables.words ? lsym_tables.words : 1)*sizeof(cl_uint), CL_MEM_READ_ONLY, "d_lsym");
	pd.d_cls = ocl_alloc(hardware, (size_t)st.kcount*cls_words*sizeof(cl_uint), CL_MEM_READ_ONLY, "d_cls");
	// persistent giant work-groups: enough to fill every compute unit several times over, they
	// take primes from a work queue.  The hash table is in local memory only (no global buffer).
	sd.giant_groups = sd.computeunits * 8;

	// print kernel config
	const uint64_t kernel_local_mem = ocl_kernel_local_mem(hardware, pd.giant);
	const uint32_t kd_mb = (uint32_t)(((uint64_t)sd.tpool * sizeof(kd) + (uint64_t)sd.psize * st.kcount * sizeof(cl_uint2)) / 1000000);
	msg("  BSGS kernel        local size %u, %u hash buckets, up to %u baby steps, %u bytes local memory\n",
	    sd.ls, sd.nb, sd.maxm, (uint32_t)kernel_local_mem);
	msg("  Segment            %u primes (targets %u MB)\n", sd.range_primes, kd_mb);

	// setup global sizes
	ocl_set_global( pd.clearn, 64 );
	ocl_set_global( pd.addsmallprimes, 256 );		// one work-item per prime below SMALL_PRIME_LIMIT (139)
	ocl_set_global( pd.getsegprimes, (sd.range/60)+1 );
	ocl_set_global( pd.setupprime, sd.psize );				// one work-item per prime
	{
		// setupk: each work-item tests SETUPK_PAIRS = 2 (prime, k) pairs (kernels/setup.cl), and the list
		// entries keep the pair index in 31 bits
		const uint64_t pairs = (uint64_t)sd.psize * st.kcount;
		if(pairs >= 0x7FFFFFFFULL){
			fprintf(stderr, "Error: too many (prime, k) pairs per segment for setupk\n");
			printf("Error: too many (prime, k) pairs per segment for setupk\n");
			exit(EXIT_FAILURE);
		}
		const uint64_t ls_k = pd.setupk.local_size;
		ocl_set_global( pd.setupk, (pairs + 2*ls_k - 1) / (2*ls_k) * ls_k );	// two pairs per work-item
	}
	ocl_set_global( pd.setuprecord, sd.psize );				// one work-item per prime
	{
		// setuptargets: SETUPT_PAIRS = 4 (prime, k) pairs per work-item (kernels/setup.cl)
		const uint64_t pairs = (uint64_t)sd.psize * st.kcount;
		const uint64_t ls_t = pd.setuptargets.local_size;
		ocl_set_global( pd.setuptargets, (pairs + 4*ls_t - 1) / (4*ls_t) * ls_t );
	}
	ocl_set_global( pd.clearresult, 64 );
	ocl_set_global( pd.clearfactors, (uint64_t)sd.computeunits * 256 );	// grid-stride over the segment's factors
	ocl_set_global( pd.giant, (uint64_t)sd.giant_groups * pd.giant.local_size );	// persistent work-groups

	// set static kernel args
	ocl_arg(pd.clearn, 0, pd.d_primecount);
	ocl_arg(pd.clearn, 1, pd.d_sum);
	ocl_arg(pd.clearn, 2, pd.d_check);		// arg 3, the segment's first p, is set for each segment

	ocl_arg(pd.clearresult, 0, pd.d_primecount);
	ocl_arg(pd.clearresult, 1, pd.d_sum);
	ocl_arg(pd.clearresult, 2, pd.d_check);

	ocl_arg(pd.getsegprimes, 3, pd.d_primes);
	ocl_arg(pd.getsegprimes, 4, pd.d_primecount);

	ocl_arg(pd.addsmallprimes, 2, pd.d_primes);
	ocl_arg(pd.addsmallprimes, 3, pd.d_primecount);

	int ai=0;
	ocl_arg(pd.setupprime, ai++, pd.d_primes);
	ocl_arg(pd.setupprime, ai++, pd.d_primecount);
	ocl_arg(pd.setupprime, ai++, pd.d_setup);
	ocl_arg(pd.setupprime, ai++, pd.d_num_survivors);
	ocl_arg(pd.setupprime, ai++, pd.d_sum);
	ai = 0;
	ocl_arg(pd.setupk, ai++, pd.d_primecount);
	ocl_arg(pd.setupk, ai++, pd.d_setup);
	ocl_arg(pd.setupk, ai++, pd.d_num_survivors);
	ocl_arg(pd.setupk, ai++, pd.d_kcnt);
	ocl_arg(pd.setupk, ai++, pd.d_cls);
	ocl_arg(pd.setupk, ai++, pd.d_lsym);
	ocl_arg(pd.setupk, ai++, pd.d_check);
	ai = 0;
	ocl_arg(pd.setuprecord, ai++, pd.d_primecount);
	ocl_arg(pd.setuprecord, ai++, pd.d_setup);
	ocl_arg(pd.setuprecord, ai++, pd.d_num_survivors);
	ocl_arg(pd.setuprecord, ai++, pd.d_tbase);
	ocl_arg(pd.setuprecord, ai++, pd.d_prec);
	ai = 0;
	ocl_arg(pd.setuptargets, ai++, pd.d_primecount);
	ocl_arg(pd.setuptargets, ai++, pd.d_setup);
	ocl_arg(pd.setuptargets, ai++, pd.d_kcnt);
	ocl_arg(pd.setuptargets, ai++, pd.d_tbase);
	ocl_arg(pd.setuptargets, ai++, pd.d_kd);
	ocl_arg(pd.setuptargets, ai++, pd.d_cls);
	ai = 0;
	ocl_arg(pd.giant, ai++, pd.d_primecount);
	ocl_arg(pd.giant, ai++, pd.d_factor);
	ocl_arg(pd.giant, ai++, pd.d_prec);
	ocl_arg(pd.giant, ai++, pd.d_kd);
	ocl_arg(pd.giant, ai++, pd.d_bitmap);
	ocl_arg(pd.giant, ai++, pd.d_check);

	ocl_arg(pd.clearfactors, 0, pd.d_primecount);
	ocl_arg(pd.clearfactors, 1, pd.d_factor);
	ocl_arg(pd.clearfactors, 2, pd.d_bitmap);

	// send class map to gpu
	ocl_write(hardware, pd.d_cls, (size_t)st.kcount*cls_words*sizeof(cl_uint), h_cls);
	if(lsym_tables.words) ocl_write(hardware, pd.d_lsym, (size_t)lsym_tables.words*sizeof(cl_uint), lsym_tables.bits);
	free(lsym_tables.bits);
	free(h_cls);
	// (the bitmap was written to the GPU when d_bitmap was allocated)

	// status/fraction done and checkpoint intervals, on a monotonic clock
	auto boinc_last = std::chrono::steady_clock::now();
	auto ckpt_last = boinc_last;

	// initialization: from the start of main() (BOINC and OpenCL setup, input file, Q choice, kernel
	// builds, buffers, uploads queued) to the first segment
	const auto total_start_time = std::chrono::steady_clock::now();
	{
		const double init_sec = std::chrono::duration<double>(total_start_time - sd.program_start).count();
		msg("  Initialization     %.3f s\n", init_sec);
		msg_out("\n");
	}

//	float kernel_ms;
	const double irsize = (st.pmax > st.pmin) ? 1.0 / (double)(st.pmax - st.pmin) : 1.0;	// st.pmax is -P + 1 (exclusive)
	statusState status = { std::chrono::steady_clock::now(), st.p, 0.0 };

	// Kernel queue limit.
	// Segments are queued in batches.  After the first segment of a batch a marker is queued with an
	// event.  Once the batch holds queue_target segments the CPU sleep-waits on that event, so about
	// queue_target-1 segments (~0.1 second of GPU work) stay queued and the GPU never runs dry.
	// queue_target adapts to the measured segment time.  The event is a marker only, no data is read
	// (a read event caused high CPU usage on Windows).
	const double queue_seconds = 0.1;		// target depth of the kernel queue
	const uint32_t queue_max = 100;
	cl_event batch_event = NULL;
	bool batch_pending = false;			// event of the current batch not yet waited on
	uint32_t batch_segments = 0;			// segments queued in the current batch
	uint32_t prev_batch_segments = 0;		// size of the previous batch
	uint64_t batch_total_segments = 0;		// sum of the sizes of the batches waited on, for the average
	uint64_t batch_count = 0;			// number of batches waited on
	uint32_t queue_target = 2;			// batch size, start small until a segment has been timed
	bool batch_timing_valid = false;		// last_batch_done is from a continuously busy GPU
	std::chrono::steady_clock::time_point last_batch_done;

	// Factor array budget.  The factors found since the last read of the results (the queue is
	// drained and getResults reads them) stay in the GPU's factor array, and the GPU is not read in
	// between.  So the host limits the primes queued between two reads to a budget: half of the
	// array divided by the factors per prime of the last interval (an upper estimate: the count plus
	// 3 standard deviations), and at most 64 times that interval's primes.  The first interval is
	// 16 segments.  Where factors are sparse the budget passes the 1 minute checkpoint after two
	// reads, and from then on the results are only read at the checkpoints.  A budget below one
	// segment makes the segments smaller (seg_primes).  The budget is an estimate: an overflow
	// anyway only costs the segments queued after the one that overflowed.  The segments before it
	// are kept and the sieve goes on from it (see getResults), with a budget below what overflowed.
	const double budget_fill = 0.5 * sd.numresults;	// factors the budget aims for
	uint32_t seg_primes = sd.range_primes;		// primes per segment, at most range_primes
	uint32_t min_seg_primes = seg_primes;		// the smallest used, for the report
	uint64_t budget = 16 * (uint64_t)seg_primes;	// primes to queue before the next read
	uint64_t queued = 0;				// primes queued since the last read (seg_primes per segment)
	uint64_t read_count = 0, overflow_count = 0;	// reads of the results, and those that found an overflow

	ocl_run(hardware, pd.clearresult);

	// main search loop: queue a segment, then read the results if they are due
	while(true){

		if(st.p < st.pmax){

			// segment length for about seg_primes primes at this p
			const uint64_t seg_start = st.p;
			const uint64_t range = segment_range(st.p, seg_primes);
			uint64_t stop = st.p + range;
			if(stop > st.pmax || stop < st.p){
				// ck overflow
				stop = st.pmax;
			}

			// clear prime count, and record the segment's start as the rollback point
			ocl_arg(pd.clearn, 3, seg_start);
			ocl_run(hardware, pd.clearn);

			// test small primes that cannot be generated with getsegprimes kernel
			if(st.p < SMALL_PRIME_LIMIT){
				uint64_t stop_sm = (stop > SMALL_PRIME_LIMIT) ? SMALL_PRIME_LIMIT : stop;
				ocl_arg(pd.addsmallprimes, 0, st.p);
				ocl_arg(pd.addsmallprimes, 1, stop_sm);
				ocl_run(hardware, pd.addsmallprimes);
				st.p = stop_sm;
			}

			// get a segment of primes (2-PRPs)
			int32_t wheelidx;
			uint64_t kernel_start = st.p;
			findWheelOffset(kernel_start, wheelidx);

			ocl_arg(pd.getsegprimes, 0, kernel_start);
			ocl_arg(pd.getsegprimes, 1, stop);
			ocl_arg(pd.getsegprimes, 2, wheelidx);
			ocl_set_global( pd.getsegprimes, (range/60)+1 );
			ocl_run(hardware, pd.getsegprimes);
//		float kernel_ms = ocl_run_timed(hardware, pd.getsegprimes);
//		printf("%f ms gsp\n",kernel_ms);

			// setup sieve primes, power residue classes, choose BSGS steps per prime
			ocl_run(hardware, pd.setupprime);
			ocl_run(hardware, pd.setupk);
			ocl_run(hardware, pd.setuprecord);
			ocl_run(hardware, pd.setuptargets);
//		kernel_ms = ocl_run_timed(hardware, pd.setupprime);
//		kernel_ms += ocl_run_timed(hardware, pd.setupk);
//		kernel_ms += ocl_run_timed(hardware, pd.setuprecord);
//		printf("%f ms setup\n",kernel_ms);

			// BSGS: persistent work-groups take prime records from a device work queue, one launch
			// per segment, the host does not need the record count
			ocl_run(hardware, pd.giant);
//		kernel_ms = ocl_run_timed(hardware, pd.giant);
//		printf("%f ms giant\n",kernel_ms);

			// remove this segment's factored terms from the bitmap, after all its BSGS kernels
			ocl_run(hardware, pd.clearfactors);

			st.p = stop;
			queued += seg_primes;

			// first segment of a batch: queue the marker the CPU will wait on
			if(!batch_pending){
				batch_event = ocl_marker_event(hardware);
				batch_pending = true;
				batch_segments = 0;
			}
			++batch_segments;

			// limit the kernel queue: sleep until the first segment of this batch is done
			if(batch_segments >= queue_target){
				waitOnEvent(hardware, batch_event);
				batch_pending = false;

				// Between the previous batch's first segment completing and this batch's first segment
				// completing, the GPU ran exactly prev_batch_segments segments (the rest of the previous
				// batch plus this batch's first).  Size the next batch for queue_seconds of GPU work.
				const auto now = std::chrono::steady_clock::now();
				if(batch_timing_valid){
					const double batch_sec = std::chrono::duration<double>(now - last_batch_done).count();
					const double seg_sec = batch_sec / prev_batch_segments;
					double target = (seg_sec > 0) ? queue_seconds / seg_sec : queue_max;
					if(target < 2) target = 2;			// keep at least one segment queued while waiting
					if(target > queue_max) target = queue_max;
					queue_target = (uint32_t)target;
				}
				last_batch_done = now;
				prev_batch_segments = batch_segments;
				batch_total_segments += batch_segments;
				++batch_count;
				batch_timing_valid = true;
			}
		}

		const auto time_curr = std::chrono::steady_clock::now();
		// update BOINC fraction done every 2 sec
		if( time_curr - boinc_last >= std::chrono::seconds(2) ){
    			double fd = (double)(st.p-st.pmin)*irsize;
			boinc_fraction_done(fd);
			print_status(st, status);
			boinc_last = time_curr;
		}

		// Read the results at the end of the range, at the 1 minute checkpoint, or when the next
		// segment would pass the factor array budget.  Only the first two write a checkpoint.
		const bool at_end = (st.p >= st.pmax);
		const bool ckpt_due = (time_curr - ckpt_last > std::chrono::seconds(60));
		if( at_end || ckpt_due || queued + seg_primes > budget ){
			if(batch_pending){
				waitOnEvent(hardware, batch_event);
				batch_pending = false;
			}
			sleepCPU(hardware);
			drainInfo di;
			boinc_begin_critical_section();
			getResults(pd, st, sd, hardware, h_primecount, at_end || ckpt_due, di);
			++read_count;
			const bool done = at_end && !di.overflow;
			if(done){
				boinc_fraction_done(1.0);
				finalizeResults(st, sd);
			}
			boinc_end_critical_section();
			if(done) break;
			if(ckpt_due) ckpt_last = time_curr;
			ocl_run(hardware, pd.clearresult);
			batch_timing_valid = false;		// the queue was drained, restart the timing

			// the next interval's budget, from the factors per prime of the segments kept
			const double f = di.factors;
			double rate = di.primes ? (f + 3.0 * sqrt(f) + 3.0) / (double)di.primes : 0.0;	// factors per prime
			uint64_t limit = 64 * std::max<uint64_t>(di.primes, seg_primes);
			if(di.overflow){
				++overflow_count;
				// the segment that overflowed (about seg_primes primes) had more than the rest of the array
				rate = std::max(rate, ((double)sd.numresults - f) / seg_primes);
				limit = (di.primes + seg_primes) / 2;
				if(di.segments == 0 && seg_primes <= 1){
					fprintf(stderr,"Error: factor buffer overflow: more than %u factors in the smallest segment at p = %" PRIu64 "\n", sd.numresults, st.p);
					printf("Error: factor buffer overflow: more than %u factors in the smallest segment at p = %" PRIu64 "\n", sd.numresults, st.p);
					exit(EXIT_FAILURE);
				}
			}
			budget = limit;
			if(rate > 0 && budget_fill / rate < (double)budget) budget = (uint64_t)(budget_fill / rate);
			if(budget < 1) budget = 1;
			seg_primes = (uint32_t)std::min<uint64_t>(sd.range_primes, budget);
			min_seg_primes = std::min(min_seg_primes, seg_primes);
			queued = 0;
		}

	}

	// average kernel queue batch size (segments queued per CPU sleep-wait)
	const double avg_batch = batch_count ? (double)batch_total_segments / (double)batch_count : 0.0;
	// sieve time: from the first segment to the last results written (this run only when resumed)
	const double sieve_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - total_start_time).count();

	msg("\nResults\n");
	msg("  Factors            %" PRIu64 "\n", st.factorcount);
	msg("  Primes             %" PRIu64 "\n", st.primecount);
	msg("  Other factors      %" PRIu64 " (of terms not in the input or already factored)\n", st.dupcount);
	msg_out("  Checksum           %016" PRIX64 "\n", st.checksum);	// stdout only
	msg("  Sieve time         %.3f s\n", sieve_sec);
	msg("  Average batch      %.1f segments (%" PRIu64 " batches)\n", avg_batch, batch_count);
	sd.result_reads = read_count;
	sd.overflow_reads = overflow_count;
	sd.min_seg_primes = min_seg_primes;
	if(overflow_count || min_seg_primes < sd.range_primes)
		msg("  Result reads       %" PRIu64 " (%" PRIu64 " after a factor array overflow, segments down to %u primes)\n", read_count, overflow_count, min_seg_primes);
	else
		msg("  Result reads       %" PRIu64 "\n", read_count);
	msg("Sieve complete\n");

	// cleanup
	free(h_primecount);
	free_sequences(sd, st);
	cleanup(pd, sd, st);

}





