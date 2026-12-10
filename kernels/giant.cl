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
	  Local memory holds NB buckets of four 15-bit fingerprints and an overflow flag (one ulong per bucket).
	  Global memory holds the 16-bit baby step index j for every slot.
	  A lookup reads one bucket (usually), compares 4 fingerprints at once, and stops at a bucket
	  that never overflowed.  On a fingerprint match we read j from global memory and confirm with
	  a powmod, B^-j == gamma.  False fingerprint matches are about 1 in 8000 bucket reads.
	  setuprecord caps m at PLAN_MAXM = 2*NB (50% load).  The host always builds NB = PLAN_MAXM/2 =
	  2048 buckets (16KB), so m <= 4096.

	  Bucket layout (one ulong = four 15-bit fingerprint lanes in 16-bit fields, lane 0 in the low bits):
	    bit 63..48   47..32   31..16   15   14..0
	        lane 3   lane 2   lane 1   OVF  lane 0      a lane value of 0 means empty
	  Inserts treat each bucket as two uints (word 0 = lanes 0,1, word 1 = lanes 2,3) so they can
	  use 32-bit local atomic_cmpxchg.  Slot index in global memory = bucket*4 + lane.

	  Overflow flag (OVF, bit 15): an insert that finds a bucket full sets its flag before it moves on
	  to the next bucket (linear probing).  A value stored past its home bucket h set the flag of every
	  bucket from h up to the one it is in, so a lookup can stop at the first bucket without the flag:
	  no value of its home bucket is stored further on.  The flag is only set on a full bucket, so it
	  never marks an empty lane 0.  Stopping at an unflagged bucket instead of at a bucket with an empty
	  lane cuts the probes of a warp, which waits for its slowest lane: at 50% load many buckets are
	  full, few have overflowed.

	Thread start powers B^-lid and B^(m*lid) are built by doubling in local memory, ~4 mulmods
	per work-item.

	Persistent work-groups: the host launches a fixed number of work-groups (8 per compute unit)
	once per segment.  Each work-group takes the next prime record from a work queue
	(g_primecount[4], cleared by clearn) until it reaches the setup kernels' record count
	(g_primecount[3]).  The global baby step index table is only needed per work-group, so it is
	sized by the number of work-groups, not the number of primes in a segment, and cheap and
	expensive primes balance across work-groups automatically.

	Variable names used below, and the symbol each stands for in the description above:

	  class_mod      D = lcm(d, QSUB), the modulus of the subsequence (n == NMIN + hoff mod D)
	  baby_steps     m
	  giant_steps    M
	  num_k          S, number of BSGS targets (surviving k and subsequences) for this prime
	  baby_val       B^-j for the work-item's current j
	  u_first, u_count  the work-item's chunk of the S*M (target, giant step) pairs, numbered t*M + i
	  t0, i0         the first pair of the chunk
	  giant_start    B^(m*i0), the work-item's first giant step power
	  gamma          target * B^(m*i) for the work-item's current giant step i of its current target
	  B_order        order of B, if it was found to be < m
	  pinv, mont_one montgomery constant p^-1 mod 2^64 (q in common.cl / prec), 1 in montgomery form

*/

#define NUM_SLOTS (NB*4)			// hash slots: NB buckets x 4 lanes
#define HASH_MUL32 0x9E3779B1u			// 2^32 / golden ratio (odd), multiplicative hash
#define LANE_ONES 0x0001000100010001UL		// 1 in each 16-bit lane
#define LANE_FP_BITS 0x7FFF7FFF7FFF7FFFUL	// the fingerprint bits of each 16-bit lane
#define FP_MASK 0x7FFFu				// 15-bit fingerprints
#define OVF_FLAG 0x8000u			// bucket overflow flag, bit 15 of word 0 (lane 0's top bit)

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

// Hash a montgomery value: returns its home bucket in [0, NB) and writes a nonzero 15 bit
// fingerprint (0 is reserved to mark an empty lane).
// Only the low 32 bits of the value are hashed, with one 32-bit multiply: the values are fully reduced
// residues spread over [0, p), so their low bits are already uniform, and below 2^32 the low word is the
// whole value.  The odd multiplier makes the hash a bijection of the low word: the bucket comes from its
// top bits (all 32 bits of the value mixed in) and the fingerprint from its low 15 bits.  The hash only
// places values in the table, it changes no value computed, so it does not change the checksum.
STATIC_INLINE uint hash_position(ulong value, uint *fingerprint){
	const uint hash = (uint)value * HASH_MUL32;
	const uint fp = hash & FP_MASK;
	*fingerprint = fp ? fp : 1u;
	return mul_hi(hash, (uint)NB);	// scale top bits to [0, NB) without a divide
}

// Insert baby step value B^-j with index j.  The fingerprint goes into the first empty lane of
// the home bucket (or the next bucket with room, linear probing); j goes into the matching slot
// of the global index table.  Lock free: lanes are claimed with 32-bit atomic_cmpxchg.  A full bucket
// gets its overflow flag before the insert moves on (the cmpxchg of a lane 0 or 1 insert into the same
// word fails on the flag change and retries, lane 0 is already in use when the flag is set).
STATIC_INLINE void hash_insert(__local uint *l_words, __global ushort *g_baby_idx, ulong value, uint j){
	uint fp;
	uint bucket = hash_position(value, &fp);
	while(true){
		for(uint word = 0; word < 2; ++word){		// each bucket is two uints of two lanes
			__local uint *word_ptr = &l_words[(bucket<<1) + word];
			uint old_word = *word_ptr;
			while(true){
				uint new_word, lane;
				if( !(old_word & FP_MASK) ){		new_word = old_word | fp;		lane = 0;	}
				else if( !(old_word >> 16) ){		new_word = old_word | (fp << 16);	lane = 1;	}
				else break;			// both lanes of this word used
				const uint prev = atomic_cmpxchg(word_ptr, old_word, new_word);
				if(prev == old_word){
					g_baby_idx[(bucket<<2) + (word<<1) + lane] = (ushort)j;
					return;
				}
				old_word = prev;		// lost the race, retry this word
			}
		}
		if( !(l_words[bucket<<1] & OVF_FLAG) ) atomic_or(&l_words[bucket<<1], OVF_FLAG);	// bucket full: flag it
		bucket = (bucket + 1 == NB) ? 0 : bucket + 1;		// linear probe
	}
}

// returns j with B^-j == value, or -1
// Probes buckets from the home bucket until one without the overflow flag (see Overflow flag above).
// The SWAR test (x - LANE_ONES) & ~x & 0x8000.. is nonzero iff some 16-bit lane of x is zero (x below
// 2^15 in every lane): applied to (bucket^fp_lanes) with the flag masked off it finds matching
// fingerprints.  Fingerprint matches are confirmed with B_inv^j == value.
STATIC_INLINE int hash_lookup(__local const ulong *l_buckets, __global const ushort *g_baby_idx, ulong value, ulong B_inv, ulong p, ulong pinv, ulong mont_one){
	uint fp;
	uint bucket = hash_position(value, &fp);
	const ulong fp_lanes = (ulong)fp * LANE_ONES;		// fp copied into all 4 lanes
	while(true){
		const ulong bucket_val = l_buckets[bucket];
		const ulong diff = (bucket_val ^ fp_lanes) & LANE_FP_BITS;	// a lane is 0 where the fingerprint matches
		if( (diff - LANE_ONES) & ~diff & ~LANE_FP_BITS ){
			// at least one lane might match, check each
			for(uint lane = 0; lane < 4; ++lane){
				if( ((bucket_val >> (lane<<4)) & FP_MASK) == fp ){
					const uint j = g_baby_idx[(bucket<<2) + lane];
					if( powm(B_inv, j, p, pinv, mont_one) == value ) return (int)j;
				}
			}
		}
		if( !(bucket_val & OVF_FLAG) ) return -1;	// bucket never overflowed: not found
		bucket = (bucket + 1 == NB) ? 0 : bucket + 1;
	}
}

// p divides k*b^n+c.  Record it if the term is still in the bitmap.  Otherwise (n is not a term of the input, or the term
// was factored in an earlier segment) count it in the work-item's private counter (added to g_primecount[6] once, when
// the kernel exits).
STATIC_INLINE void report_factor(__global uint *g_primecount, __global factor *g_factor, __global uint *g_bitmap, ulong p, uint k_idx, uint n, uint *dup_count){
	if( term_remaining(g_bitmap, k_idx, n) ){
		const uint factor_idx = atomic_inc(&g_primecount[2]);
		factor fac = {p, (int)n, klist[k_idx]};
		// never write past the factor array.  The host stops with an error on a count above the array,
		// and on the sticky flag g_primecount[9], which still shows the overflow if the 32-bit count
		// wraps around (and would then overwrite earlier entries).  Set with an atomic (work-items of
		// several work-groups can set it at once), which only runs on an overflow.
		if(factor_idx < NUMRESULTS) g_factor[factor_idx] = fac;
		else atomic_or(&g_primecount[9], 1u);
	}
	else ++(*dup_count);
}

/*
	Kernel arguments
	  g_primecount   [2] factor count, [3] number of prime records from setup, [6] count of factors of terms not in the bitmap (not in the input, or already factored),
	                 [9] set to 1 if a factor did not fit g_factor (sticky until clearresult)
	  g_factor       output factors
	  g_prec         per-prime records from the setup kernel
	  g_kd           target pool from setuptargets: rec.S targets per record, starting at rec.toff
	  g_primecount   [4] work queue position, next prime record to take
	  g_baby_idx     baby step index table, NUM_SLOTS ushorts per work-group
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
				__global ushort * g_baby_idx,
				__global uint * g_bitmap,
				__global uint * g_check ) {

	const uint group = get_group_id(0);
	const uint lid = get_local_id(0);
	const uint local_size = get_local_size(0);

	LOCAL ulong l_buckets[NB];		// hash table fingerprints (also scratch for start powers)
	LOCAL uint l_B_order;			// smallest j > 0 with B^-j == 1, or 0xffffffff
	LOCAL uint l_next_prime;		// record index taken from the work queue
	LOCAL uint l_check[2];			// this work-group's checksum {lo, hi}

	const uint num_records = g_primecount[3];	// written by setuprecord, which ran before this kernel
	__global ushort *g_baby_idx_wg = g_baby_idx + (size_t)group * NUM_SLOTS;	// this work-group's index table
	uint dup_count = 0;				// factors of terms not in the bitmap, this work-item
	ulong check = 0;				// this work-item's checksum
	if(lid == 0){ l_check[0] = 0; l_check[1] = 0; }	// visible after the work queue barrier below

	while(true){

	// take the next prime record from the work queue
	// This barrier also ends the previous prime: no work-item touches the previous prime's local or
	// global tables after it.  lid 0 may write l_next_prime while others still finish the previous
	// prime's giant steps; that is safe because every work-item read l_next_prime before the later
	// barriers of that prime, which lid 0 has also passed.
	if(lid == 0) l_next_prime = atomic_inc(&g_primecount[4]);
	barrier(CLK_LOCAL_MEM_FENCE | CLK_GLOBAL_MEM_FENCE);
	const uint prime_pos = l_next_prime;		// record index in g_prec
	if(prime_pos >= num_records) break;		// uniform for the whole group, queue is empty

	const prec rec = g_prec[prime_pos];
	const ulong p = rec.p, pinv = rec.q, mont_one = rec.one;
	const uint baby_steps = rec.m, giant_steps = rec.M, num_k = rec.S, class_mod = rec.d;
	__global const kd *k_data = g_kd + rec.toff;		// this prime's block of the target pool

	// thread start powers by doubling: l_pow_binv[i] = B^-i, l_pow_bm[i] = B^(m*i)
	// After the round with span r, entries [0, 2r) are filled: entry lid = entry (lid-r) * (B^-r or B^(m*r)),
	// where B^-r is the square of entry r/2.  The hash table memory is borrowed until it is cleared below.
	__local ulong *l_pow_binv = l_buckets;
	__local ulong *l_pow_bm = l_buckets + local_size;
	if(lid == 0){ l_pow_binv[0] = mont_one;	l_pow_bm[0] = mont_one; }
	if(lid == 1){ l_pow_binv[1] = rec.binv;	l_pow_bm[1] = rec.bm; }
	barrier(CLK_LOCAL_MEM_FENCE);
	for(uint span = 2; span < local_size; span <<= 1){
		if(lid >= span && lid < (span<<1)){
			ulong step_binv = l_pow_binv[span>>1];
			ulong step_bm = l_pow_bm[span>>1];
			step_binv = m_mul(step_binv, step_binv, p, pinv);	// B^-r
			step_bm = m_mul(step_bm, step_bm, p, pinv);		// B^(m*r)
			l_pow_binv[lid] = m_mul(l_pow_binv[lid-span], step_binv, p, pinv);
			l_pow_bm[lid] = m_mul(l_pow_bm[lid-span], step_bm, p, pinv);
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	ulong baby_val = l_pow_binv[lid];	// B^-j, j = lid
	const ulong binv_half = l_pow_binv[local_size >> 1];
	const ulong baby_mul = m_mul(binv_half, binv_half, p, pinv);	// B^-LS, baby stride

	// Giant step work split.  The S*M (target, giant step) pairs, numbered t*M + i, are cut into
	// contiguous chunks of ceil(S*M/LS) pairs, one per work-item, so a work-item does at most
	// ceil(S*M/LS) giant steps whatever S is (the last chunks are shorter or empty).  A work-item
	// starts at target t0 * B^(m*i0) and multiplies by B^m per step; when it reaches i = M it moves on
	// to the next target, which starts at B^0.  setuprecord's cost model uses the same split.
	// The start power B^(m*i0) is read here, while the doubling table is still in local memory.
	const uint units = num_k * giant_steps;		// S*M < 2^31 (setuprecord), so units + LS - 1 and lid*chunk do not wrap
	const uint chunk = (units + local_size - 1) / local_size;
	const uint u_first = min(lid * chunk, units);
	const uint u_count = min(chunk, units - u_first);
	const uint t0 = u_first / giant_steps;
	const uint i0 = u_first - t0 * giant_steps;
	ulong giant_start = mont_one;			// B^(m*i0)
	if(u_count){
		if(i0 < local_size){
			giant_start = l_pow_bm[i0];
		}
		else{
			// B^(m*i0) = B^(m*(i0 mod LS)) * (B^(m*LS))^(i0/LS), only when M > LS
			const ulong bm_half = l_pow_bm[local_size >> 1];
			const ulong bm_ls = m_mul(bm_half, bm_half, p, pinv);	// B^(m*LS)
			giant_start = m_mul(l_pow_bm[i0 % local_size], powm(bm_ls, i0 / local_size, p, pinv, mont_one), p, pinv);
		}
	}
	barrier(CLK_LOCAL_MEM_FENCE);

	// clear hash table.  The targets are read from the pool in global memory where they are needed
	// (once per work-item and target): a local copy would cost TMAX*8 bytes of local memory per
	// work-group, and so resident work-groups, for little.
	for(uint i = lid; i < NB; i += local_size) l_buckets[i] = 0;
	if(lid == 0) l_B_order = 0xffffffffu;
	barrier(CLK_LOCAL_MEM_FENCE);

	// baby steps, with local mem atomic inserts
	// work-item lid handles j = lid, lid+LS, lid+2*LS, ...  (baby_val stepped by B^-LS)
	// No barrier per round: every j < m is inserted.  If some j > 0 has B^-j == 1, the order of B is
	// the smallest such j (atomic_min), and the table then holds each power of B one or more times.
	// Only the order path below can see duplicates, and it reduces the j it finds mod the order.
	__local uint *l_words = (__local uint *)l_buckets;
	for(uint j = lid; j < baby_steps; j += local_size){
		if(j && baby_val == mont_one) atomic_min(&l_B_order, j);	// order of B found
		check += baby_val;
		hash_insert(l_words, g_baby_idx_wg, baby_val, j);
		baby_val = m_mul(baby_val, baby_mul, p, pinv);
	}
	barrier(CLK_LOCAL_MEM_FENCE | CLK_GLOBAL_MEM_FENCE);

	const uint B_order = l_B_order;

	if(B_order != 0xffffffffu){
		// order of B < m: table holds every power of B, u == j (mod ord)
		// one lookup per target, then report every n = NMIN + hoff + D*(j0 + B_order*t) in range.
		// The table may hold a power of B under several j (all j < m were inserted), so the lookup
		// can return any of them: j0 = j mod B_order is the smallest solution.
		for(uint t = lid; t < num_k; t += local_size){
			check += k_data[t].tgt;
			const int j = hash_lookup(l_buckets, g_baby_idx_wg, k_data[t].tgt, rec.binv, p, pinv, mont_one);
			if(j >= 0){
				const kd kdata = k_data[t];
				const uint j0 = (uint)j % B_order;
				const ulong n_step = (ulong)class_mod * B_order;
				for(ulong n = (ulong)NMIN + kdata.hoff + (ulong)class_mod * j0; n <= NMAX; n += n_step){
					report_factor(g_primecount, g_factor, g_bitmap, p, kdata.kidx, (uint)n, &dup_count);
				}
			}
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
			const int j = hash_lookup(l_buckets, g_baby_idx_wg, gamma, rec.binv, p, pinv, mont_one);
			if(j >= 0){
				const kd kdata = k_data[t];
				const ulong n = (ulong)NMIN + kdata.hoff + (ulong)class_mod * ((ulong)giant_i * baby_steps + (uint)j);
				if(n <= NMAX){
					report_factor(g_primecount, g_factor, g_bitmap, p, kdata.kidx, (uint)n, &dup_count);
				}
			}
			if(++giant_i == giant_steps){
				giant_i = 0;					// next target, from B^0
				if(++t < num_k) gamma = k_data[t].tgt;
			}
			else{
				gamma = m_mul(gamma, bm, p, pinv);		// next giant step
			}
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
// set to the factor count at the start of the segment by the clearn kernel.
__kernel void clearfactors(__global const uint * g_primecount, __global const factor * g_factor, __global uint * g_bitmap){

	uint end = g_primecount[2];
	if(end > NUMRESULTS) end = NUMRESULTS;

	for(uint i = g_primecount[5] + get_global_id(0); i < end; i += get_global_size(0)){
		factor f = g_factor[i];
		uint kidx = 0;
		while(klist[kidx] != f.k) ++kidx;	// k values in klist are unique (sign gives c)
		uint n_off = (uint)f.n - NMIN;
		size_t word_idx = (size_t)kidx * WORDS_PER_SEQ + (n_off >> 5);
		atomic_and(&g_bitmap[word_idx], ~(1u << (n_off & 31u)));
	}
}
