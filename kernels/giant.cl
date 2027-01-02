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

	giant.cl - Bryan Little, Nov 30 2026

	the baby-step-giant-step algorithm in local memory, one work-group per sieve prime

	Factors: every prime of a segment that divides a term still in the bitmap reports it (read-only
	test).  The clearfactors kernel removes those terms after the segment, and the host keeps only
	the smallest verified factor of each term, so the smallest factor is reported regardless of the
	order in which the GPU runs the primes of a segment.

	For each target (setup kernel output: one per k and subsequence) we want u with
	tgt * B^u == 1,  B = BASE^D,  D = lcm(d, QSUB),  0 <= u < m*M.
	Write u = i*m + j:  tgt * (B^m)^i == B^-j.
	Baby steps store B^-j for 0 <= j < m.  Giant steps i multiply by B^m (one mulmod per giant step).
	Then n = NMIN + hoff + D*u.

	Hash table:
	  Local memory holds NB buckets of four 16-bit fingerprints (one ulong per bucket), nothing else:
	  the baby step index j is not stored.  A lookup reads one bucket (usually), compares 4
	  fingerprints at once, and stops at a bucket with an empty lane.  A fingerprint match makes the
	  value a candidate (false fingerprint matches are about 1 in 10^4 lookups at full load, fewer at
	  the usual lower loads, and a true match is a factor).  After the giant steps the work-group
	  solves the prime's candidates together: every work-item steps its baby steps j = lid, lid+LS, ...
	  again (at most ceil(m/LS) mulmods) and compares each B^-j with the listed values.  A global
	  table of j (one scattered 16-bit store per baby step) cost more than the rare recomputation.
	  setuprecord caps m at PLAN_MAXM = 2*NB (50% load): lookups that miss probe until a bucket with
	  an empty lane, and a warp waits for its slowest lane (~3 bucket reads at 50% load, ~13 at 75%).
	  The host always builds NB = PLAN_MAXM/2 = 2048 buckets (16KB), so m <= 4096.

	  Bucket layout (one ulong = four 16-bit lanes, lane 0 in the low bits):
	    bit 63..48   47..32   31..16   15..0
	        lane 3   lane 2   lane 1   lane 0      a lane value of 0 means empty
	  Inserts treat each bucket as two uints (word 0 = lanes 0,1, word 1 = lanes 2,3) so they can
	  use 32-bit local atomic_cmpxchg.  An insert makes its first two attempts without a loop (most
	  succeed at the first): a loop around an atomic costs more (see hash_insert).

	Thread start powers B^-lid and B^(m*i0) come from four 16-entry tables of powers of B^-1 and
	B^m and the two powers B^-256 and B^(256*m), built by 66 work-items with one barrier from B^-1,
	B^m, B^-16 and B^(16m) in the prime's record (at most 5 dependent mulmods), then one mulmod
	per power for i < 256.

	Persistent work-groups: the host launches a fixed number of work-groups (8 per compute unit)
	once per segment.  Each work-group takes the next prime record from a work queue
	(g_primecount[4], cleared by clearn) until it reaches the setup kernels' record count
	(g_primecount[3]), so cheap and expensive primes balance across work-groups automatically.
	The queue is read one prime ahead (the atomic during the baby steps, the record during the
	giant steps), so neither latency is waited for between primes.

	Variable names used below, and the symbol each stands for in the description above:

	  class_mod      D = lcm(d, QSUB), the modulus of the subsequence (n == NMIN + hoff mod D)
	  baby_steps     m
	  giant_steps    M
	  num_k          S, number of BSGS targets (surviving k and subsequences) for this prime
	  baby_start     B^-lid, the work-item's first baby step
	  baby_val       B^-j for the work-item's current j
	  u_first, u_count  the work-item's chunk of the S*M (target, giant step) pairs, numbered t*M + i
	  t0, i0         the first pair of the chunk
	  giant_start    B^(m*i0), the work-item's first giant step power
	  gamma          target * B^(m*i) for the work-item's current giant step i of its current target
	  B_order        order of B, if it was found to be < m
	  pinv, mont_one montgomery constant p^-1 mod 2^64 (q in common.cl / prec), 1 in montgomery form

*/

// NB a power of 2 (the host uses PLAN_MAXM/2): bucket positions and offsets by shifts and masks, no multiply
#if NB >= 2 && NB <= (1 << 24) && (NB & (NB - 1)) == 0
#define NB_POW2 1
#define NB_LOG2 ((NB >= 2) + (NB >= 4) + (NB >= 8) + (NB >= 16) + (NB >= 32) + (NB >= 64) + (NB >= 128) + (NB >= 256) + \
		 (NB >= 512) + (NB >= 1024) + (NB >= 2048) + (NB >= 4096) + (NB >= 8192) + (NB >= 16384) + (NB >= 32768) + \
		 (NB >= 65536) + (NB >= 131072) + (NB >= 262144) + (NB >= 524288) + (NB >= 1048576) + (NB >= 2097152) + \
		 (NB >= 4194304) + (NB >= 8388608) + (NB >= 16777216))
#endif
#define HASH_MUL 0x9E3779B1u			// 2^32 / golden ratio, multiplicative hash
#define LANE_ONES 0x00010001u			// 1 in each 16-bit lane of a word
#define LANE_HIGH_BITS 0x80008000u		// top bit of each 16-bit lane of a word

// nonzero iff some 16-bit lane of x is zero (exact: a zero lane never borrows into the lanes below it)
#define LANE_ZERO(x) (((x) - LANE_ONES) & ~(x) & LANE_HIGH_BITS)
// The lanes of a bucket are filled in order (word 0 low, word 0 high, word 1 low, word 1 high: an insert
// takes the first empty lane, and fingerprints are never 0), so a word has an empty lane iff its high
// lane is empty, and a bucket iff the high lane of word 1 is.
#define WORD_HAS_ROOM(w) ((w) < 0x10000u)

// Is k*b^n+c still a candidate?  Read only: bits are cleared by the clearfactors kernel after
// the whole segment has run, so every prime in a segment that divides a remaining term reports it,
// and the host keeps the smallest.
STATIC_INLINE int term_remaining( __global const uint *g_bitmap, const uint seq_idx, const uint n ){

	if(n < NMIN || n > NMAX)
		return 0;

	uint n_off = n - NMIN;
	size_t word_idx = (size_t)seq_idx * WORDS_PER_SEQ + (n_off >> 5);
	uint bit_mask  = 1u << (n_off & 31u);

	return (g_bitmap[word_idx] & bit_mask) != 0;
}

// Hash a montgomery value: returns its home bucket in [0, NB) and writes a nonzero 16 bit
// fingerprint (0 is reserved to mark an empty lane).  Only the low 32 bits of the value are hashed:
// the values are fully reduced residues spread over [0, p), so for p > 2^32 their low 32 bits are
// uniform, and for smaller p they are the whole value.  One 32-bit multiply: the bucket is the top
// of the product (NB <= 2048, so at most 11 bits) and the fingerprint bits 5..20, below them.
STATIC_INLINE uint hash_position(ulong value, uint *fingerprint){
	const uint hash = (uint)value * HASH_MUL;
	const uint fp = (hash >> 5) & 0xFFFFu;
	*fingerprint = fp ? fp : 1u;
#ifdef NB_POW2
	return hash >> (32 - NB_LOG2);		// NB a power of 2: the same as mul_hi(hash, NB), a shift instead of a multiply
#else
	return mul_hi(hash, (uint)NB);		// scale to [0, NB) without a divide
#endif
}

// Insert baby step value B^-j.  The fingerprint goes into the first empty lane of the home bucket
// (or the next bucket with room, linear probing).  Lock free: lanes are claimed with 32-bit
// atomic_cmpxchg on the bucket's two words (word 0 = lanes 0,1, word 1 = lanes 2,3).  j is not stored:
// a lookup that matches a fingerprint makes the value a candidate, and the work-group finds its j
// by stepping through the baby steps again (see the giant kernel).
// One attempt to put fp into the first empty lane of a bucket whose current words are bucket_val,
// without branches: returns 1 if it did, 0 if the bucket is full or another work-item changed the
// word first (then bucket_val holds the word's new value).
STATIC_INLINE int hash_try_insert(__local uint *l_words, uint bucket, uint2 *bucket_val, uint fp){
	const uint word = WORD_HAS_ROOM(bucket_val->x) ? 0u : 1u;	// the first word with an empty lane
	const uint old_word = word ? bucket_val->y : bucket_val->x;
	if( !WORD_HAS_ROOM(old_word) ) return 0;			// both words full
	const uint new_word = old_word | ((old_word & 0xFFFFu) ? (fp << 16) : fp);	// the word's first empty lane
	const uint prev = atomic_cmpxchg(&l_words[(bucket<<1) + word], old_word, new_word);
	if(prev == old_word) return 1;
	if(word) bucket_val->y = prev; else bucket_val->x = prev;
	return 0;
}

// Insert baby step value B^-j.  The fingerprint goes into the first empty lane of the home bucket
// (or the next bucket with room, linear probing).  Lock free: lanes are claimed with 32-bit
// atomic_cmpxchg on the bucket's two words (word 0 = lanes 0,1, word 1 = lanes 2,3).  The first
// attempt is outside any loop: it succeeds for most values, and a loop around an atomic costs a
// lot more on some compilers (NVIDIA adds forward progress code to it).  j is not stored: a lookup
// that matches a fingerprint makes the value a candidate, and the work-group finds its j by
// stepping through the baby steps again (see the giant kernel).
STATIC_INLINE void hash_insert(__local uint *l_words, ulong value){
	uint fp;
	uint bucket = hash_position(value, &fp);
	// First attempt without reading the bucket: most buckets are empty when a value is inserted, and
	// then fp goes into lane 0.  (Word 1 is only written when word 0 is full, so word 0 == 0 means
	// the bucket is empty.)
	uint2 bucket_val;
	bucket_val.x = atomic_cmpxchg(&l_words[bucket << 1], 0u, fp);
	if(bucket_val.x == 0u) return;
	bucket_val.y = l_words[(bucket << 1) + 1];
	if( hash_try_insert(l_words, bucket, &bucket_val, fp) ) return;
	// a second attempt, also outside the loop: the lane lost a race (bucket_val holds the new word),
	// or the home bucket is full
	if( !WORD_HAS_ROOM(bucket_val.y) ){
		bucket = (bucket + 1 == NB) ? 0 : bucket + 1;
		bucket_val = ((__local const uint2 *)l_words)[bucket];
	}
	if( hash_try_insert(l_words, bucket, &bucket_val, fp) ) return;
	while(true){
		if( !WORD_HAS_ROOM(bucket_val.y) ){
			bucket = (bucket + 1 == NB) ? 0 : bucket + 1;		// bucket full, linear probe
			bucket_val = ((__local const uint2 *)l_words)[bucket];
		}
		if( hash_try_insert(l_words, bucket, &bucket_val, fp) ) return;
	}
}

// the low 16 bits of x in both 16-bit lanes of a word.  NVIDIA: one byte permute (prmt, sm_20), where the
// compiler would otherwise multiply by 0x10001 on the multiply pipe, which the mulmods keep busy.
STATIC_INLINE uint lanes16(uint x){
#if defined(__NV_CL_C_VERSION)
	uint r;
	asm("prmt.b32 %0, %1, 0, 0x1010;" : "=r"(r) : "r"(x));
	return r;
#else
	return (x & 0xFFFFu) | (x << 16);
#endif
}

// Is value possibly in the table?  Returns 1 if a probed bucket holds its fingerprint, else 0.
// Probes buckets from the home bucket until one has an empty lane (an insert would have stopped
// there).  LANE_ZERO of bucket^fp_lanes finds a matching fingerprint (each bucket is tested as its
// two 32-bit words), WORD_HAS_ROOM of word 1 an empty lane.  A match is only a candidate (16-bit
// fingerprints, about 1 false match in 10^4 lookups at full load): the giant kernel finds its j
// or rejects it.
STATIC_INLINE int hash_probe(__local const uint2 *l_buckets, ulong value){
	const uint hash = (uint)value * HASH_MUL;
	const uint fp_lanes = (hash & 0x001FFFE0u) ? lanes16(hash >> 5) : LANE_ONES;	// the fingerprint of hash_position in both lanes of a word
#ifdef NB_POW2
	// the home bucket's byte offset, hash_position's bucket * 8, from shifts and a mask (no multiply)
	uint off = (hash >> (32 - NB_LOG2 - 3)) & ((NB - 1u) << 3);
	#define PROBE_BUCKET(o) (*(__local const uint2 *)((__local const uchar *)l_buckets + (o)))
	#define PROBE_NEXT(o) (((o) + 8u) & ((NB - 1u) << 3))
#else
	uint fp;
	uint off = hash_position(value, &fp);
	#define PROBE_BUCKET(o) (l_buckets[o])
	#define PROBE_NEXT(o) (((o) + 1 == NB) ? 0 : (o) + 1)
#endif
	while(true){
		const uint2 bucket_val = PROBE_BUCKET(off);
		const uint d0 = bucket_val.x ^ fp_lanes, d1 = bucket_val.y ^ fp_lanes;	// a lane is 0 where the fingerprint matches
		if( LANE_ZERO(d0) | LANE_ZERO(d1) ) return 1;
		if( WORD_HAS_ROOM(bucket_val.y) ) return 0;	// bucket has an empty lane, not found
		off = PROBE_NEXT(off);
	}
	#undef PROBE_BUCKET
	#undef PROBE_NEXT
}

// p divides k*b^n+c.  Record it if the term is still in the bitmap.  Otherwise (n is not a term of the input, or the term
// was factored in an earlier segment) count it in the work-item's private counter (added to g_primecount[6] once, when
// the kernel exits).
// Never write past the factor array.  A factor that does not fit sets the sticky flag g_primecount[9] (with an atomic:
// work-items of several work-groups can set it at once) and returns false, and the host keeps the segments before this
// one and sieves this one and the later ones again (clearn, getResults).
STATIC_INLINE bool report_factor(__global uint *g_primecount, __global factor *g_factor, __global uint *g_bitmap, ulong p, uint k_idx, uint n, uint *dup_count){
	if( term_remaining(g_bitmap, k_idx, n) ){
		const uint factor_idx = atomic_inc(&g_primecount[2]);
		if(factor_idx >= NUMRESULTS){
			atomic_or(&g_primecount[9], 1u);
			return false;
		}
		const factor fac = {p, (int)n, klist[k_idx]};
		g_factor[factor_idx] = fac;
	}
	else ++(*dup_count);
	return true;
}

// Candidate list: values whose fingerprint matched in a lookup, solved by the whole work-group
// after the prime's giant steps.  CAND_MAX entries per prime; a work-item whose candidate does not
// fit solves it alone (solve_serial).  Lookups that match are rare: about 1 in 10^4 or fewer are
// false fingerprint matches, and a true match is a factor.
#define CAND_MAX 32

// l_pow: four 16-entry tables, then B^-256 and B^(256*m) (see the giant kernel)
#define TAB_BINV_256 64
#define TAB_BM_256 65
#define TAB_SIZE 66

// x^e from a table pair tab[b] = x^b, tab[16+a] = x^(16a), a, b < 16, and x256 = x^256:
// x^(e mod 256) in one multiply, times (x^256)^(e/256) only for e >= 256.
STATIC_INLINE ulong tab_pow(__local const ulong *tab, ulong x256, uint e, ulong p, ulong pinv, ulong mont_one){
	ulong r = m_mul(tab[e & 15], tab[16 + ((e >> 4) & 15)], p, pinv);
	if(e >> 8) r = m_mul(r, powm(x256, e >> 8, p, pinv, mont_one), p, pinv);
	return r;
}
#define REC_WORDS 20			// sizeof(prec) / 4

// j in [0, m) with B^-j == value, or -1, by stepping B^-j from j = 0: the smallest such j.
// Only for a candidate that did not fit the list.
STATIC_INLINE int solve_serial(ulong value, ulong B_inv, uint m, ulong p, ulong pinv, ulong mont_one){
	ulong v = mont_one;
	for(uint j = 0; j < m; ++j){
		if(v == value) return (int)j;
		v = m_mul(v, B_inv, p, pinv);
	}
	return -1;
}

// Report the factors of target t for a baby step j with B^-j == target * B^(m*giant_i).
// Giant path (B_order == 0xffffffff): the baby steps are distinct, so j is unique, u = giant_i*m + j.
// Order path: every target is looked up once (giant_i = 0), and every n == NMIN + hoff + D*j0
// (mod D*B_order) in range is reported for the smallest solution j0 < B_order.
STATIC_INLINE void report_solution(__global uint *g_primecount, __global factor *g_factor, __global uint *g_bitmap,
		__global const kd *k_data, ulong p, uint class_mod, uint baby_steps, uint B_order,
		uint t, uint giant_i, uint j, uint *dup_count){
	// After a factor array overflow nothing more is reported (a volatile read, not cached), so the 32-bit factor count
	// stays near NUMRESULTS and cannot wrap around onto the entries the host keeps.  These factors, and the count of
	// the others, are discarded anyway.
	if( ((volatile __global uint *)g_primecount)[9] ) return;
	const kd kdata = k_data[t];
	if(B_order == 0xffffffffu){
		const ulong n = (ulong)NMIN + kdata.hoff + (ulong)class_mod * ((ulong)giant_i * baby_steps + j);
		if(n <= NMAX) report_factor(g_primecount, g_factor, g_bitmap, p, kdata.kidx, (uint)n, dup_count);
	}
	else{
		const ulong n_step = (ulong)class_mod * B_order;
		for(ulong n = (ulong)NMIN + kdata.hoff + (ulong)class_mod * j; n <= NMAX; n += n_step){
			if(!report_factor(g_primecount, g_factor, g_bitmap, p, kdata.kidx, (uint)n, dup_count)) break;
		}
	}
}

/*
	Kernel arguments
	  g_primecount   [2] factor count, [3] number of prime records from setup, [6] count of factors of terms not in the bitmap (not in the input, or already factored),
	                 [9] set to 1 if a factor did not fit g_factor (sticky until clearresult): no more
	                     factors are counted, and clearfactors removes none
	  g_factor       output factors
	  g_prec         per-prime records from the setup kernel
	  g_kd           target pool from setuptargets: rec.S targets per record, starting at rec.toff
	  g_primecount   [4] work queue position, next prime record to take
	  g_bitmap       remaining candidate terms, one bit per (k, n)
	  NUMRESULTS     size of g_factor (compile time define)
	  g_check        work checksum {lo, hi}: every baby step value B^-j and every giant step value
	                 target * B^(m*i) (in the order path, which does no giant steps, every target) is added.  The values are
	                 fully reduced Montgomery residues, already spread over [0, p), so they are added
	                 as they are: no hash, 2 instructions per step (the prime is hashed in setupk)
*/
__kernel void giant(
				__global uint * g_primecount,
				__global factor * g_factor,
				__global const prec * g_prec,
				__global const kd * g_kd,
				__global uint * g_bitmap,
				__global uint * g_check ) {

	const uint lid = get_local_id(0);
	const uint local_size = get_local_size(0);

	LOCAL ulong l_buckets[NB] __attribute__((aligned(16)));	// hash table fingerprints (16-byte aligned: cleared with 16-byte stores)
	LOCAL ulong l_pow[TAB_SIZE];		// start power tables, see below
	LOCAL prec l_rec;			// the record of the next prime, loaded ahead
	LOCAL ulong l_cand_val[CAND_MAX];	// candidates: looked up value
	LOCAL uint l_cand_pos[CAND_MAX];	// candidates: target index
	LOCAL uint l_cand_gi[CAND_MAX];		// candidates: giant step index
	LOCAL uint l_ncand;			// candidates this prime (may exceed CAND_MAX: those were solved alone)
	LOCAL uint l_B_order;			// smallest j > 0 with B^-j == 1, or 0xffffffff
	LOCAL uint l_next_prime;		// record index taken from the work queue
	LOCAL uint l_check[2];			// this work-group's checksum {lo, hi}

	const uint num_records = g_primecount[3];	// written by setuprecord, which ran before this kernel
	uint dup_count = 0;				// factors of terms not in the bitmap, this work-item
	ulong check = 0;				// this work-item's checksum

	// The work queue is read one prime ahead: lid 0 takes the next record index during the baby steps
	// of the current prime, and work-items 0..19 copy that record (20 words) into l_rec during its giant
	// steps, so neither the queue atomic nor the record load is waited for between primes.
	if(lid == 0){ l_check[0] = 0; l_check[1] = 0; l_next_prime = atomic_inc(&g_primecount[4]); }
	barrier(CLK_LOCAL_MEM_FENCE);
	if(lid < REC_WORDS){
		const uint pos = l_next_prime;
		if(pos < num_records) ((__local uint *)&l_rec)[lid] = ((__global const uint *)(g_prec + pos))[lid];
	}

	while(true){

	// This barrier also ends the previous prime: no work-item touches the previous prime's local
	// tables after it, and l_rec and l_next_prime hold this prime.
	barrier(CLK_LOCAL_MEM_FENCE);
	const uint prime_pos = l_next_prime;		// record index in g_prec
	if(prime_pos >= num_records) break;		// uniform for the whole group, queue is empty

	const prec rec = l_rec;
	const ulong p = rec.p, pinv = rec.q, mont_one = rec.one;
	const uint baby_steps = rec.m, giant_steps = rec.M, num_k = rec.S, class_mod = rec.d;
	__global const kd *k_data = g_kd + rec.toff;		// this prime's block of the target pool

	// Start powers.  Work-items 0..63 each compute one entry of four 16-entry tables:
	//   l_pow[b]      = B^-b        l_pow[16+a] = B^(-16a)
	//   l_pow[32+b]   = B^(m*b)     l_pow[48+a] = B^(16*m*a)       (a, b < 16)
	// as powers of B^-1, B^-16, B^m and B^(16m) from the record (at most 5 dependent multiplies),
	// and work-items 64 and 65 B^-256 and B^(256*m) (4 squarings of B^-16 and B^(16m); with a local
	// size of 64, work-items 0 and 32 after their entry).  Every work-item then builds
	// the powers it needs from them with tab_pow, one multiply for an exponent below 256.  The other
	// work-items clear the hash table meanwhile; one barrier for both.
	if(lid < 64){
		const uint e = lid & 15;
		const ulong base = (lid & 32) ? ((lid & 16) ? rec.bm16 : rec.bm) : ((lid & 16) ? rec.binv16 : rec.binv);
		// base^e = base^(e mod 4) * (base^4)^(e/4): 6 mulmods, at most 5 dependent
		const ulong x2 = m_sqr(base, p, pinv);
		const ulong x3 = m_mul(x2, base, p, pinv);
		const ulong x4 = m_sqr(x2, p, pinv);
		const ulong x8 = m_sqr(x4, p, pinv);
		const ulong x12 = m_mul(x8, x4, p, pinv);
		const uint lo = e & 3, hi = e >> 2;
		const ulong a = (lo == 0) ? mont_one : (lo == 1) ? base : (lo == 2) ? x2 : x3;
		const ulong b = (hi == 0) ? mont_one : (hi == 1) ? x4 : (hi == 2) ? x8 : x12;
		l_pow[lid] = m_mul(a, b, p, pinv);
	}
	if( (local_size >= 128) ? (lid == 64 || lid == 65) : ((lid & 31) == 0) ){
		const bool of_bm = (local_size >= 128) ? (lid & 1) : (lid & 32);
		ulong x = of_bm ? rec.bm16 : rec.binv16;
		for(uint i = 0; i < 4; ++i) x = m_sqr(x, p, pinv);	// x^256 = (x^16)^16
		l_pow[of_bm ? TAB_BM_256 : TAB_BINV_256] = x;
	}
#if (NB & 1) == 0
	for(uint i = lid; i < NB/2; i += local_size) ((__local uint4 *)l_buckets)[i] = (uint4)(0u);	// two buckets per store
#else
	for(uint i = lid; i < NB; i += local_size) l_buckets[i] = 0;
#endif
	if(lid == 0){ l_B_order = 0xffffffffu; l_ncand = 0; }
	barrier(CLK_LOCAL_MEM_FENCE);

	// B^-lid, the work-item's first baby step, and the baby stride B^-LS (LS is a power of 2, at least 64)
	const ulong binv_256 = l_pow[TAB_BINV_256];
	const ulong baby_start = tab_pow(l_pow, binv_256, lid, p, pinv, mont_one);
	const ulong baby_mul = (local_size < 256) ? l_pow[16 + (local_size >> 4)]
			     : (local_size == 256) ? binv_256 : powm(binv_256, local_size >> 8, p, pinv, mont_one);

	// Giant step work split.  The S*M (target, giant step) pairs, numbered t*M + i, are cut into
	// contiguous chunks of ceil(S*M/LS) pairs, one per work-item, so a work-item does at most
	// ceil(S*M/LS) giant steps whatever S is (the last chunks are shorter or empty).  A work-item
	// starts at target t0 * B^(m*i0) and multiplies by B^m per step; when it reaches i = M it moves on
	// to the next target, which starts at B^0.  setuprecord's cost model uses the same split.
	const uint units = num_k * giant_steps;		// S*M < 2^31 (setuprecord), so units + LS - 1 and lid*chunk do not wrap
	const uint chunk = (units + local_size - 1) / local_size;
	const uint u_first = min(lid * chunk, units);
	const uint u_count = min(chunk, units - u_first);
	const uint t0 = u_first / giant_steps;
	const uint i0 = u_first - t0 * giant_steps;
	const ulong giant_start = u_count ? tab_pow(l_pow + 32, l_pow[TAB_BM_256], i0, p, pinv, mont_one) : mont_one;	// B^(m*i0)

	// baby steps, with local mem atomic inserts
	// work-item lid handles j = lid, lid+LS, lid+2*LS, ...  (baby_val stepped by B^-LS)
	// No barrier per round: every j < m is inserted.  If some j > 0 has B^-j == 1, the order of B is
	// the smallest such j (atomic_min), and the table then holds each power of B one or more times.
	// Only the order path below can see duplicates, and it reports only the solution j < B_order.
	// lid 0 takes the next prime from the work queue here (every work-item read l_next_prime above).
	uint next_pos = 0;
	if(lid == 0) next_pos = atomic_inc(&g_primecount[4]);
	__local uint *l_words = (__local uint *)l_buckets;
	{
		ulong baby_val = baby_start;
		uint j = lid;
		if(j < baby_steps) while(true){
			if(j && baby_val == mont_one) atomic_min(&l_B_order, j);	// order of B found
			check += baby_val;
			hash_insert(l_words, baby_val);
			j += local_size;
			if(j >= baby_steps) break;
			baby_val = m_mul(baby_val, baby_mul, p, pinv);		// the next baby step (none after the last)
		}
	}
	if(lid == 0) l_next_prime = next_pos;
	barrier(CLK_LOCAL_MEM_FENCE);

	const uint B_order = l_B_order;
	// the next prime's record: loaded now, written to l_rec after the giant steps (every work-item
	// copied this prime's record before the barrier above)
	uint next_word = 0;
	if(lid < REC_WORDS){
		const uint pos = l_next_prime;
		if(pos < num_records) next_word = ((__global const uint *)(g_prec + pos))[lid];
	}

	// A lookup that matches a fingerprint adds the value to the candidate list (target t, giant step
	// giant_i), or, if the list is full, the work-item solves it alone.
	#define ADD_CANDIDATE(value, t_idx, g_idx) do{ \
		const uint ci = atomic_inc(&l_ncand); \
		if(ci < CAND_MAX){ l_cand_val[ci] = (value); l_cand_pos[ci] = (t_idx); l_cand_gi[ci] = (g_idx); } \
		else{ \
			const int js = solve_serial((value), rec.binv, baby_steps, p, pinv, mont_one); \
			if(js >= 0) report_solution(g_primecount, g_factor, g_bitmap, k_data, p, class_mod, baby_steps, B_order, (t_idx), (g_idx), (uint)js, &dup_count); \
		} \
	}while(0)

	if(B_order != 0xffffffffu){
		// order of B < m: table holds every power of B, u == j (mod ord)
		// one lookup per target, then every n = NMIN + hoff + D*(j0 + B_order*t) in range is reported.
		for(uint t = lid; t < num_k; t += local_size){
			const ulong tgt = k_data[t].tgt;
			check += tgt;
			if( hash_probe((__local const uint2 *)l_buckets, tgt) ) ADD_CANDIDATE(tgt, t, 0u);
		}
	}
	else{
		// giant steps: gamma = target * B^(m*i), a table hit B^-j == gamma gives u = i*m + j.
		// The work-item's chunk runs u_count steps from (t0, i0): gamma is multiplied by B^m per step,
		// and set to the next target when i reaches M, so a giant step costs one mulmod and one lookup.
		const ulong bm = rec.bm;
		uint t = t0, giant_i = i0;
		ulong gamma = u_count ? m_mul(k_data[t0].tgt, giant_start, p, pinv) : 0;	// target * B^(m*i0)
		for(uint c = 0; c < u_count; ++c){
			check += gamma;		// every (target, giant step) pair exactly once
			if( hash_probe((__local const uint2 *)l_buckets, gamma) ) ADD_CANDIDATE(gamma, t, giant_i);
			if(++giant_i == giant_steps){
				giant_i = 0;					// next target, from B^0
				if(++t < num_k) gamma = k_data[t].tgt;
			}
			else if(c + 1 < u_count){
				gamma = m_mul(gamma, bm, p, pinv);		// next giant step (none after the chunk's last)
			}
		}
	}
	#undef ADD_CANDIDATE
	if(lid < REC_WORDS) ((__local uint *)&l_rec)[lid] = next_word;

	// solve the candidates: every work-item steps its baby steps j = lid, lid+LS, ... again and
	// compares each B^-j with every listed value.  ncand is the same for the whole work-group.
	// In the giant path the baby steps are distinct, so a candidate has at most one j.  In the order
	// path only j < B_order reports (the table holds each power of B under several j).
	barrier(CLK_LOCAL_MEM_FENCE);
	const uint ncand = min(l_ncand, (uint)CAND_MAX);
	if(ncand){
		ulong baby_val = baby_start;
		for(uint j = lid; j < baby_steps && j < B_order; j += local_size){
			for(uint c = 0; c < ncand; ++c){
				if(baby_val == l_cand_val[c])
					report_solution(g_primecount, g_factor, g_bitmap, k_data, p, class_mod, baby_steps, B_order, l_cand_pos[c], l_cand_gi[c], j, &dup_count);
			}
			baby_val = m_mul(baby_val, baby_mul, p, pinv);
		}
	}

	}	// next prime (the work queue barrier at the top separates primes)

	// copy the count of factors of terms not in the bitmap to global mem
	if(dup_count) atomic_add(&g_primecount[6], dup_count);

	// checksum: work-items into the work-group sum, then one global add per work-group.
	// Every work-item left the loop at the same barrier, so all are here.
	ck_add_local(l_check, check);
	barrier(CLK_LOCAL_MEM_FENCE);
	if(lid == 0) ck_add_global(g_check, ((ulong)l_check[1] << 32) | l_check[0]);
}



// After all BSGS kernels of a segment: remove the terms factored in this segment from the bitmap.
// Factors of this segment are g_factor[g_primecount[5] .. g_primecount[2]), g_primecount[5] is
// set to the factor count at the start of the segment by the clearn kernel.  After a factor array
// overflow (g_primecount[9]) nothing is removed, from the segment that overflowed on: the host
// discards their factors and sieves them again, with the bitmap as it was at their start.
__kernel void clearfactors(__global const uint * g_primecount, __global const factor * g_factor, __global uint * g_bitmap){

	if(g_primecount[9]) return;
	const uint end = g_primecount[2];	// at most NUMRESULTS without an overflow

	for(uint i = g_primecount[5] + get_global_id(0); i < end; i += get_global_size(0)){
		factor f = g_factor[i];
		uint kidx = 0;
		while(klist[kidx] != f.k) ++kidx;	// k values in klist are unique (sign gives c)
		uint n_off = (uint)f.n - NMIN;
		size_t word_idx = (size_t)kidx * WORDS_PER_SEQ + (n_off >> 5);
		atomic_and(&g_bitmap[word_idx], ~(1u << (n_off & 31u)));
	}
}
