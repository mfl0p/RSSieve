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

#include <chrono>
#include <cstdio>	// FILE (my_fopen)

// MAX_SEQUENCES (most sequences in the input file) is in subseq.h, included below

// g_primecount words: [0] primes in the segment, [1] largest prime count, [2] factors, [3] BSGS
// records, [4] giant work queue, [5] factor count at segment start, [6] factors of terms not in the bitmap,
// [7] target pool position, [8] peak target pool use, [9] factor array overflow flag.
// The rollback point, the start of the last segment begun before an overflow (clearn): [10] segments
// begun since clearresult, [11-12] the segment's first p, [13] [6] at its start, [14-15] the prime
// total and [16-17] the work checksum at its start ({lo, hi}); [5] is its factor count.
#define PRIMECOUNT_WORDS 18

// Upper limit on local memory per work-group for every kernel, on any GPU.  The device's own
// CL_DEVICE_LOCAL_MEM_SIZE is used if it is smaller.  The BSGS hash table is sized to fit under it.
#define MAX_LOCAL_MEM 32768

// Upper limit on the BSGS hash table (8 bytes per bucket, 4 slots).  The table always has
// PLAN_MAXM/2 buckets (subseq.h), checked against this at compile time: 2048 buckets are 16KB of
// local memory and keep every slot index and baby step index in 16 bits.
#define MAX_BUCKETS 2048

// Primes per segment (one launch of each kernel) per compute unit.  The giant kernel's persistent
// work-groups (8 per compute unit) then take about PRIMES_PER_CU/8 primes each per launch, which
// keeps them busy while the slowest primes finish and spreads the per-launch overhead.
// Segment memory grows with it, mostly the BSGS target pool: about TPOOL_MARGIN * mean targets
// per prime * psize * 16 bytes (g_kd), plus psize * KCOUNT * 8 bytes (g_kcnt).
#define PRIMES_PER_CU 1024

// The BSGS targets of a segment's primes share one pool (g_kd), each prime a block of its own S
// targets.  It holds TPOOL_MARGIN times the mean targets per prime from the Q model (measured on production-like
// inputs, the sum over a segment's ~10^5 primes varies by well under 1%; not a bound: setuprecord
// records the peak use and the host stops on an overflow), and never more than psize * TMAX.
#define TPOOL_MARGIN 1.25

// addsmallprimes generates the primes below SMALL_PRIME_LIMIT, getsegprimes sieves with them (7..797)
// and starts at SMALL_PRIME_LIMIT.  Must match the lists in kernels/addsmallprimes.cl and getsegprimes.cl.
#define SMALL_PRIME_LIMIT 800

typedef struct {
	cl_ulong p;
	cl_int n;
	cl_int k;
} factor;


// BABY_COST, GIANT_COST and the BSGS plan constants are in subseq.h
#include "subseq.h"

// per-prime BSGS record, must match kernels/common.cl
typedef struct {
	cl_ulong p, q, one;
	cl_ulong binv, bm;
	cl_ulong binv16, bm16;	// B^-16 and B^(16m)
	cl_uint d, m, M, S;
	cl_uint toff, pad;	// toff: start of the prime's targets in the target pool
} prec;

// per-prime setup data, written by setupprime, read by setupk, setuprecord and setuptargets.  The host
// only sizes the buffer with it (psize times this struct): the kernels store the same fields as a
// structure of arrays, one array of PSIZE entries per field (the SI_ indices in kernels/setup.cl,
// which must list the same fields)
#define MAX_ACTIVE_COMPONENTS_HOST 16		// MAX_ACTIVE_COMPONENTS in subseq.h
typedef struct {
	cl_ulong p, pinv, mont_one, r_squared, mont_base, cofactor, base_to_nmin;
	cl_ulong class_base, class_base_inv, smooth_order;
	cl_ulong comp_generator[MAX_ACTIVE_COMPONENTS_HOST];
	cl_ulong comp_exp[MAX_ACTIVE_COMPONENTS_HOST];
	cl_uint class_mod, num_comp, memb_mask;
	cl_uint n_sub, cls_mod, cls_off, res_step, nmin_mod_cls, nmin_neg_mod_d, sort_key;
	cl_uint comp_modulus[MAX_ACTIVE_COMPONENTS_HOST];
	cl_uint comp_order[MAX_ACTIVE_COMPONENTS_HOST];
	cl_uint comp_crt[MAX_ACTIVE_COMPONENTS_HOST];
} sinfo;

// per (prime,k) data, must match kernels/common.cl
typedef struct {
	cl_ulong tgt;
	cl_uint kidx;
	cl_uint hoff;
} kd;

// Checkpoint format and search version.  Increase it whenever the checkpoint layout (workStatus),
// the search (which factors are accepted, the BSGS plan, the Q model) or the checksum definition
// changes: a checkpoint written by another version is then not used, and the work unit restarts
// instead of mixing two versions' results and checksums.
#define CHECKPOINT_VERSION 1
#define STATE_FILENAME_A "stateA.ckp"	// the two checkpoint files, written in turn
#define STATE_FILENAME_B "stateB.ckp"
// the self test's (run E): other names, so it never touches a work unit's checkpoint in the same directory
#define TEST_STATE_FILENAME_A "rssieve_selftest_stateA.ckp"
#define TEST_STATE_FILENAME_B "rssieve_selftest_stateB.ckp"

typedef struct {
	uint32_t version;	// CHECKPOINT_VERSION of the program that wrote the checkpoint
	uint32_t subseq_q;	// subsequence modulus Q of the run
	uint64_t input_hash;	// hash of the input (input_hash() in cl_sieve.cpp), before any factor is removed
	uint64_t pmin, pmax, p, checksum, primecount, factorcount, last_trickle, state_sum, dupcount;
	uint32_t nmin, nmax, base;
	int32_t kcount;
	int klist[MAX_SEQUENCES];
} workStatus;

typedef struct {
	uint32_t computeunits, numresults, range, psize, lmemsize;
	uint32_t range_primes;	// target primes per segment
	uint32_t giant_groups;	// persistent BSGS work-groups per launch
	uint32_t nb;		// hash buckets per work-group (4 slots each)
	uint32_t maxm;		// max baby steps per prime
	uint32_t ls;		// BSGS kernel local size: the driver's largest (0), or lower for the self test
	uint32_t subseq_q;	// subsequence modulus Q (divisor of 720), chosen at start-up
	uint32_t tmax;		// most BSGS targets (k, subsequence) per prime for this Q
	double mean_targets;	// mean targets per prime for this Q, from the Q model (0 if not sampled)
	uint64_t tpool;		// target pool entries (g_kd), shared by the primes of a segment
	bool verbose;		// -v option
	bool write_checksum;	// -checksum option: write the checksum line to the factor file
	uint32_t forced_q;	// self test: run with this Q (0 = choose with the model)
	uint32_t seg_primes;	// self test: primes per segment (0 = PRIMES_PER_CU per compute unit)
	bool test_resume;	// self test (run E): resume from a checkpoint file at start-up, as a normal run does
	uint64_t test_resumed_p;	// self test: p of the checkpoint the run resumed from (0: started from the beginning)
	uint64_t result_reads, overflow_reads;	// set by the sieve: reads of the GPU results, and those after a factor array overflow
	uint32_t min_seg_primes;	// set by the sieve: the fewest primes per segment it used
	size_t bitmap_bits_per_sequence;
	size_t bitmap_words_per_sequence;
	size_t bitmap_total_words;
	uint64_t maxalloc;
	bool test, write_state_a_next, nvidia;
	const char *input_file, *factor_file;
	uint32_t *bitmap;
	uint64_t terms;		// terms read from the input file
	uint32_t file_nmin;	// smallest n in the input file (st.nmin is rounded down to even)
	uint64_t pmax_user;	// -P as given, the last p searched (st.pmax is -P + 1, the exclusive loop limit)
	std::chrono::steady_clock::time_point program_start;	// start of main(), for the initialization time
} searchData;

typedef struct {
	cl_mem d_factor;
	cl_mem d_sum;
	cl_mem d_check;		// work checksum {lo, hi} between checkpoints (see README, Checksum)
	cl_mem d_primes, d_setup, d_num_survivors, d_prec, d_kd, d_cls, d_lsym;
	cl_mem d_kcnt, d_tbase;	// per (prime, k) class offset and first slot, per prime target pool block
	cl_mem d_primecount;
	cl_mem d_bitmap;
	oclKernel addsmallprimes, setupprime, setupk, setuprecord, setuptargets, clearn, clearresult, getsegprimes, giant, clearfactors;
} progData;

void cl_sieve( oclDevice hardware, workStatus & st, searchData & sd );
bool write_state( workStatus & st, searchData & sd );	// the next checkpoint file (A or B), from st

void run_test( oclDevice hardware, workStatus & st, searchData & sd );

void read_input(workStatus & st, searchData & sd);

int factor_can_be_used(const searchData &sd, const workStatus &st, uint32_t K, char sign, uint32_t n);
void mark_factor_used(searchData &sd, const workStatus &st, uint32_t K, char sign, uint32_t n);

void free_sequences(searchData &sd, workStatus &st);

// fopen of a (BOINC logical) file name: resolved to the physical name first, stops with an error if
// it cannot be resolved; NULL if the file cannot be opened
FILE *my_fopen(const char *filename, const char *mode);



