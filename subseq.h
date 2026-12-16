/*
	Copyright (C) 2026 Bryan Little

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
	subseq.h - residue class maps and the choice of the subsequence modulus Q

	Each k is split into subsequences n == r (mod Q), Q a divisor of 720, and only the
	subsequences that still contain terms are searched.  For a prime p whose power residue
	class modulus is d, the BSGS runs in base b^D with D = lcm(d, Q): a k in class
	n == h (mod d) becomes one BSGS target for every subsequence n == r (mod D), r == h (mod d),
	whose class mod gcd(D,720) still has terms.  Q = 1 is the plain residue class method (D = d, one target per k).
*/
#ifndef SUBSEQ_H
#define SUBSEQ_H

#include <stddef.h>
#include <stdint.h>

// Most sequences (k, c) in the input file.  It sizes the per k host tables (klist in workStatus, the
// quadratic character tables, the Q model samples).  The kernels are built for the actual count
// (KCOUNT).  Limits on raising it:
//  - setuprecord and bsgs_cost need S*M < 2^31 for the largest m (static_assert in cl_sieve.cpp)
//  - the setup program holds klist and lsym_mod/off/inv as __constant arrays, 20 bytes per
//    sequence, plus about 3.5KB of other tables, within the 64KB OpenCL constant memory minimum
#define MAX_SEQUENCES 512

// divisors of 720, used for the per-k class density bitmaps
#define CLS_MOD 720

extern int cls_divoff[CLS_MOD+1];	// bit offset of the classes mod g, for g | 720
extern uint32_t cls_words;		// uint32 words per k in the class map

// For every k and every divisor g of 720, one bit per class c mod g: set if the input
// has a remaining n with n == c (mod g).  Returns kcount*cls_words words.
uint32_t *build_class_map(const int kcount, const uint32_t nmin, const uint32_t nmax,
			  const uint32_t *bitmap, const size_t words_per_sequence);

// Upper bound on the number of BSGS targets for one prime with subsequence modulus q:
// the sum over k of the classes mod q that still have terms.
uint32_t subseq_max_targets(const uint32_t *cls_map, int kcount, uint32_t q);

// The BSGS plan.  setuprecord chooses each prime's baby steps m and giant steps M with these
// constants, not with the device's local size or hash table size, and choose_subseq_q models Q with
// them.  So every device computes the same baby and giant step values for every prime, which the
// checksum includes (see README, Checksum).  The giant kernel runs the plan with the device's own
// local size; it needs a hash table of PLAN_MAXM/2 buckets (MAX_BUCKETS in cl_sieve.h).
// Changing any of these, BABY_COST, GIANT_COST or the SETUP_*_COST weights can change the plan or Q
// and so the checksum.
#define PLAN_LS 256		// m is planned in multiples of 256 baby steps
#define PLAN_MAXM 4096		// at most 4096 baby steps (2048 buckets at 50% load)
#define BABY_COST 12		// cost of one round of baby steps (one per work-item), giant step units
#define GIANT_COST 6		// cost of one round of giant steps (multiply and lookup)

// Choose Q by modelling the setup and BSGS cost on a sample of primes from pmin, with the plan
// above.  The cost is summed in integers, so the choice depends only on the input, pmin and the
// program, never on the device or compiler.  forced_q > 0 (a divisor of 720, see
// subseq_q_valid) models only that Q (the emulator and the self test).
// Returns Q and sets *tmax to subseq_max_targets(Q), *mean_targets to the mean targets per sample
// prime for Q.
int subseq_q_valid(uint32_t q);		// 1 if q is one of the Q the model can choose (a divisor of 720)

uint32_t choose_subseq_q(const int *klist, int kcount, uint32_t base, uint32_t nmin, uint32_t nmax,
			 uint64_t pmin, const uint32_t *cls_map, uint32_t forced_q,
			 uint32_t *tmax, double *mean_targets, int verbose);

// Power residue components (see kernels/setup.cl): the primes q <= COMP_MAX_PRIME, with q^a capped at
// 2^6, 3^3, 5^2, 7^2 and q for larger q.  At most MAX_ACTIVE_COMPONENTS of them divide p-1 for p < 2^64
// (the product of the first 16 primes is above 2^64).
#define COMP_MAX_PRIME 97
#define MAX_ACTIVE_COMPONENTS 16

// Component tables for the setup kernels: NUM_COMPONENTS, MAX_ACTIVE_COMPONENTS, comp_prime,
// comp_max_power, comp_qinv (q^-1 mod 2^64) and comp_qlim (floor((2^64-1)/q)).
char *component_constants(void);

// Quadratic character tables.  For each k, (K'/p) with K' = -c*k depends only on p mod 4|s|,
// where s is the signed squarefree part of K'.  The table of k has one bit per odd residue
// r mod M = 4|s|, bit (r-1)/2 set if (K'/p) = +1 for p == r (mod M).  setupk reads it
// to skip the K'^E powmod of a k that the quadratic character already rules out.
typedef struct {
	uint32_t *bits;		// all tables, kcount entries below index into it
	uint32_t words;		// size of bits in uint32 words
	uint32_t mod[MAX_SEQUENCES];	// M for each k, 0 if the k has no table (too large)
	uint32_t off[MAX_SEQUENCES];	// word offset of each k's table in bits
	uint64_t inv[MAX_SEQUENCES];	// floor((2^64-1)/M), so p mod M needs no division
} legendre_tables_t;

#define LSYM_MAX_BITS_PER_K (1u << 24)		// 2MB: larger k use the Jacobi symbol in setupk
#define LSYM_MAX_BITS (1u << 27)		// 16MB for all tables

void build_legendre_tables(const int *klist, int kcount, legendre_tables_t *lt);

// "__constant uint lsym_mod[] ...; lsym_off ...; __constant ulong lsym_inv ...;" for the setup kernels
char *legendre_table_constants(const legendre_tables_t *lt, int kcount);

#endif
