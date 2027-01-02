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

	setup.cl - Bryan Little, Nov 30 2026

	For each prime p we solve k*b^n + c == 0 (mod p), written as K'*b^n == 1 with K' = -c*k.
	(c = +-1 so -c is its own inverse, no modular inverse of k is needed.)

	Power residue classes:
	  R is the part of p-1 made of the component prime powers Mi = q^a: q runs over the primes up to
	  COMP_MAX_PRIME, with q^a capped by comp_max_power (2^6, 3^3, 5^2, 7^2, q for larger q; the host
	  generates the tables, see subseq.h).  E = (p-1)/R, T = b^E.  g_i = T^(R/Mi) generates a subgroup
	  of order o_i = q^c of the Mi-th roots of unity.  d = prod(o_i) is the order of T.  A component is
	  left out of d if d*o_i*QSUB would pass 2^31 (keeps D and the n offsets below 2^31): d is then
	  the product of the orders kept, a divisor of the order of T, and n == h (mod d) is still a
	  necessary condition, only a weaker one.
	  All of this assumes p is prime.  A composite p (a base 2 strong pseudoprime that passes
	  setupprime's b^(p-1) == 1 test) gets the same steps, which can then drop or keep a k wrongly:
	  that only loses composite divisors (their prime factors are searched themselves), every
	  reported factor is verified on the host, and the work is the same on every device.
	  For each k: z = K'^E, z_i = z^(R/Mi).  A solution needs z_i in <g_i>, and then n == -dlog(z_i) (mod o_i).
	  CRT gives a single class n == h (mod d) for each surviving k.
	  d = 1 means each k either has no solutions or no restriction on n, d = 2 restricts n to one parity.

	Subsequences: the BSGS runs in base B = b^D, D = lcm(d, QSUB), QSUB a divisor of 720 chosen by the
	host.  The class n == h (mod d) of a surviving k splits into D/d subsequences n == h + j*d (mod D),
	and a subsequence becomes a BSGS target only if it starts at or below NMAX and its class
	mod gcd(D,720) has remaining terms in the input file.

	Four kernels, run in this order for each segment.  setupk and setuptargets (packing the pairs
	that still have work) and setuprecord (placing each prime's targets in the target pool) use
	local atomics and barriers:

	  setupprime	one work-item per prime.  Montgomery constants, T = b^E, the subgroup generators
			g_i and their orders, d, the CRT coefficients and generators G_i, the subsequence
			constants, b^NMIN, b^d and b^-d.  Written as a structure of arrays (see sinfo
			below): the stores of a warp go to neighbouring words, and only the components
			used are written.
	  setupk	four (prime, k) pairs per work-item, prime-major, so neighbouring work-items share a
			prime and its exponent E.  The pairs that pass the quadratic character test are
			packed into a local list before the K'^E powmod, so it runs on full warps, and
			the list is sorted by the primes' component counts and largest orders, so the
			pairs of a warp have about the same discrete log and z_i work.
			K'^E uses fixed 3-bit windows (powm_w3 in common.cl): its steps depend only on
			the length of E, not on its bits, so lanes with different primes do not
			diverge on every bit.
			Residue class of the k and the number of its subsequences that have terms;
			reserves that many target slots on the prime's counter S.
	  setuprecord	one work-item per prime.  Gives the prime a block of S entries in the target pool,
			chooses the baby/giant steps, computes the step powers and writes the record for
			the giant kernel.
	  setuptargets	four (prime, k) pairs per work-item.  The pairs with targets are packed into a
			local list, then each writes its k's BSGS targets (one per subsequence that has
			terms) into the prime's block of the target pool.

	Arithmetic notes:
	  - b^-1 = (1 + j*p)/b with j == -p^-1 (mod b), no powmod
	  - powers of the small base b (b^E, b^NMIN, b^d, b^(D*m), b^hoff) use an add chain (at most
	    3 adds) for the multiply-by-b steps when BASE is 2, 3 or 5
	  - the quadratic character (K'/p) comes from a per k table indexed by p mod 4|s|, s the
	    squarefree part of K' (a Jacobi symbol for k too large for a table).  It rejects about half
	    of the (prime, k) pairs before the 64-bit powmod K'^E, and replaces it when R == 2
	  - the prime powers dividing p-1 are found with exact division by q^-1 mod 2^64 (a divisibility
	    test and a quotient in one multiply), so E needs no 64-bit division
	  - discrete logs (orders <= COMP_MAX_PRIME or 64) are found by stepping a generator on the fly,
	    no tables.  setupk steps G_i = g_i^(c_i mod o_i) with c_i = d/o_i instead of g_i: then
	    z_i = G_i^t gives the term c_i*((o_i - t) mod o_i) of h, so the CRT is a sum of terms below d
	    (adds and conditional subtracts) and needs no division
	  - z_i^o_i == 1 (z_i in the subgroup generated by g_i) is only checked when o_i < Mi: for o_i = Mi
	    it holds for every prime p, and for a composite p the bounded discrete log loop rejects the k
	  - everything in the subsequence scan that depends only on p (D/d, G, d mod G, NMIN mod G,
	    -NMIN mod d) is computed once per prime in setupprime, so setupk and setuptargets need one
	    32-bit modulo per (prime, k)
	  - setuptargets steps by b^d only up to the k's last kept subsequence (found with bit tests
	    first).  The steps stay the same for every lane of a warp.

	Variable names used below, and the symbol each stands for in the description above:

	  p, pinv, mont_one     the sieve prime, the montgomery constant p^-1 mod 2^64 (called q in
	                        common.cl and in the prec record), and 1 in montgomery form
	  smooth_order          R, the product of the Mi
	  cofactor              E = (p-1)/R
	  (the per-prime values below are also the setup buffer fields SI_..., see sinfo)
	  num_comp              the number of components used for this p (those with Mi > 1, in order of
	                        q, so entry 0 is always q = 2)
	  comp_modulus[c]       Mi, the largest power of q (capped) that divides p-1
	  comp_exp[c]           R/Mi
	  comp_order[c]         o_i, order of the generator g_i
	  comp_generator[c]     G_i = g_i^(c_i mod o_i), the generator setupk takes discrete logs with
	  comp_crt[c]           c_i = d/o_i, the CRT coefficient of component i
	  memb_mask             bit i set if o_i < Mi (the subgroup membership check is needed)
	  class_mod             d = prod(o_i), the order of T = b^E (without left out components)
	  kprime                K' = -c*k mod p
	  kprime_pow_E          z = K'^E
	  class_offset          hoff = (h - NMIN) mod d for the residue class n == h (mod d) of a k, so the
	                        first candidate n is NMIN + hoff
	  class_base            b^d, the step between the targets of consecutive subsequences of a k
	  n_sub                 D/d, the number of subsequences of a class mod d
	  big_mod               D = lcm(d, QSUB), the giant kernel runs BSGS in base B = b^D
	  cls_mod               G = gcd(D,720) = lcm(gcd(d,720), QSUB), the modulus of the class density check
	  baby_steps            m, number of baby steps
	  giant_steps           M, number of giant steps
	  num_survivors         S, number of BSGS targets (k and subsequence) for this p

	All modular values (anything mod p) are kept in montgomery form.

*/

// Residue class components, generated by the host (component_constants in subseq.cpp):
//   NUM_COMPONENTS, MAX_ACTIVE_COMPONENTS
//   comp_prime[c]      q
//   comp_max_power[c]  largest power of q used
//   comp_qinv[c]       q^-1 mod 2^64 (odd q)
//   comp_qlim[c]       floor((2^64-1)/q): x is a multiple of odd q iff x*q^-1 <= comp_qlim

// Per-prime setup data, written by setupprime, read by setupk, setuprecord and setuptargets.
// A structure of arrays in the setup buffer: field f of prime i is entry i of the field's array of
// PSIZE entries, so the work-items of a warp (neighbouring primes) write and read neighbouring words
// instead of one 568-byte record each.  First the 64-bit fields, then the 32-bit ones; the buffer
// holds PSIZE times sizeof(sinfo) of cl_sieve.h (the same fields: keep the two lists in step).
// SI_U64(f, i) and SI_U32(f, i) are entry i of the field with index f (an lvalue).  A component field
// takes the component: SI_COMP_ORDER + c.  Only components below num_comp are written and read.
//   ulong fields (index)
#define SI_P			0
#define SI_PINV			1
#define SI_MONT_ONE		2
#define SI_R_SQUARED		3	// 2^128 mod p, m_mul(x, r_squared) puts x in montgomery form
#define SI_MONT_BASE		4	// b
#define SI_COFACTOR		5	// E (not montgomery, an exponent)
#define SI_BASE_TO_NMIN		6	// b^NMIN
#define SI_CLASS_BASE		7	// b^d
#define SI_CLASS_BASE_INV	8	// b^-d
#define SI_SMOOTH_ORDER		9	// R
#define SI_COMP_GENERATOR	10	// + c: G_i = g_i^(c_i mod o_i)
#define SI_COMP_EXP		(10 + MAX_ACTIVE_COMPONENTS)	// + c: R/Mi
#define SI_ULONGS		(10 + 2*MAX_ACTIVE_COMPONENTS)
//   uint fields (index)
#define SI_CLASS_MOD		0	// d, 0 marks a prime that is not used (p | b or composite)
#define SI_NUM_COMP		1	// components used, entry 0 is q = 2
#define SI_MEMB_MASK		2	// bit i: o_i < Mi, setupk checks z_i^o_i == 1
#define SI_N_SUB		3	// D/d
#define SI_CLS_MOD		4	// G = gcd(D,720)
#define SI_CLS_OFF		5	// divoff[G], first bit of the classes mod G in a k's class bitmap
#define SI_RES_STEP		6	// d mod G, the step of the class mod G from one subsequence to the next
#define SI_NMIN_MOD_CLS		7	// NMIN mod G
#define SI_NMIN_NEG_MOD_D	8	// (-NMIN) mod d, the start of the sum that gives hoff
#define SI_SORT_KEY		9	// setupk's list order, see setupk_sort_key
#define SI_COMP_MODULUS		10	// + c: Mi
#define SI_COMP_ORDER		(10 + MAX_ACTIVE_COMPONENTS)	// + c: o_i
#define SI_COMP_CRT		(10 + 2*MAX_ACTIVE_COMPONENTS)	// + c: c_i = d/o_i
#define SI_UINTS		(10 + 3*MAX_ACTIVE_COMPONENTS)
#define SI_U64(f, i)	(g_setup[(size_t)(f) * PSIZE + (i)])
#define SI_U32(f, i)	(((__global uint *)(g_setup + (size_t)SI_ULONGS * PSIZE))[(size_t)(f) * PSIZE + (i)])


// a * b mod p, a in montgomery form.  BASE is a compile time constant: bases 2, 3 and 5 use an
// add chain, any other base a montgomery multiply by mont_base.
// A modular add is ~6-8 instructions and a montgomery multiply ~20-25, so the chain wins for
// b = 2 and 3 and is about even for b = 5.
STATIC_INLINE ulong mul_by_base(ulong a, ulong p, ulong pinv, ulong mont_base){
#if BASE == 2
	return add(a, a, p);					// 2a
#elif BASE == 3
	return add(add(a, a, p), a, p);				// 2a + a
#elif BASE == 5
	const ulong a2 = add(a, a, p);
	return add(add(a2, a2, p), a, p);			// 4a + a
#else
	return m_mul(a, mont_base, p, pinv);			// a * b * 2^-64 with mont_base = b * 2^64
#endif
}


// b^e mod p in montgomery form: left to right square and multiply-by-base.  The exponent is left
// aligned (see powm in common.cl).
STATIC_INLINE ulong base_pow(ulong e, ulong p, ulong pinv, ulong mont_one, ulong mont_base){
	if(!e) return mont_one;
	const uint lz = clz(e);
	ulong s = (e << lz) << 1;		// the bits after the leading one, left aligned
	ulong a = mont_base;
	for(uint nb = 63 - lz; nb; --nb){
		a = m_sqr(a, p, pinv);
		if((long)s < 0) a = mul_by_base(a, p, pinv, mont_base);
		s <<= 1;
	}
	return a;
}

STATIC_INLINE uint gcd32(uint a, uint b){
	while(b){
		const uint t = a % b;
		a = b;
		b = t;
	}
	return a;
}

// a^-1 mod m for 0 < a < m < 2^31, gcd(a,m) = 1, extended Euclid
STATIC_INLINE uint modinv32(uint a, uint m){
	int t = 0, new_t = 1;
	int r = (int)m, new_r = (int)a;
	while(new_r){
		const int quot = r / new_r;
		int tmp = t - quot*new_t;	t = new_t;	new_t = tmp;
		tmp = r - quot*new_r;		r = new_r;	new_r = tmp;
	}
	return (uint)((t < 0) ? t + (int)m : t);
}

// Jacobi symbol (a/n), n odd, 32-bit
STATIC_INLINE int jacobi32(uint a, uint n){
	int t = 1;
	while(a){
		while(!(a & 1)){
			a >>= 1;
			const uint n_mod_8 = n & 7;
			if(n_mod_8 == 3 || n_mod_8 == 5) t = -t;
		}
		const uint tmp = a;	a = n;	n = tmp;
		if( (a & 3) == 3 && (n & 3) == 3 ) t = -t;
		a %= n;
	}
	return (n == 1) ? t : 0;
}

// Legendre symbol (k/p), p odd prime, k_mod_p = k mod p (already reduced by the caller), p does not divide k.
// Strip factors of 2, then reciprocity turns it into a 32-bit Jacobi symbol.
STATIC_INLINE int legendre_k(ulong k_mod_p, ulong p){
	ulong a = k_mod_p;
	int t = 1;
	while(!(a & 1)){
		a >>= 1;
		const uint p_mod_8 = (uint)(p & 7);
		if(p_mod_8 == 3 || p_mod_8 == 5) t = -t;
	}
	if(a == 1) return t;
	// (a/p) = (p/a) * (-1)^((a-1)/2 * (p-1)/2), a odd < 2^31
	if( (a & 3) == 3 && (p & 3) == 3 ) t = -t;
	return t * jacobi32((uint)(p % a), (uint)a);
}


// (K'/p) for K' = -c*k, c = +1 if k_signed > 0, from the k's table (see build_legendre_tables in
// subseq.cpp): p mod M with the precomputed reciprocal lsym_inv = floor((2^64-1)/M), then bit (r-1)/2.
// A k without a table (M too large) uses the Jacobi symbol.  p does not divide k.
STATIC_INLINE int kprime_character(uint k_idx, ulong k_abs_mod_p, int k_signed, ulong p, __global const uint *g_lsym){
	const uint mod = lsym_mod[k_idx];
	if(mod){
		ulong r = p - mul_hi(p, lsym_inv[k_idx]) * mod;	// < 3*mod
		if(r >= mod) r -= mod;
		if(r >= mod) r -= mod;
		const uint bit = (uint)r >> 1;
		return ((g_lsym[lsym_off[k_idx] + (bit >> 5)] >> (bit & 31)) & 1) ? 1 : -1;
	}
	int legendre = legendre_k(k_abs_mod_p, p);		// (k/p)
	if(k_signed > 0 && (p & 3) == 3) legendre = -legendre;	// (-1/p) = -1 for p == 3 (mod 4)
	return legendre;
}


// setupk's phase 2 work of a pair grows with the number of components (their z_i powmods and checks)
// and with the largest order (its discrete log takes up to o_i steps).  setupk sorts its list by
// this key, 64 classes of the two, so that the pairs a warp runs together take about the same
// number of steps (a warp runs each loop as long as its longest lane).  Only the order changes.
STATIC_INLINE uint setupk_sort_key(uint num_comp, uint max_order){
	const uint nc = min(num_comp, 8u);			// 1..8
	const uint oc = (max_order <= 2) ? 0 : (max_order <= 4) ? 1 : (max_order <= 8) ? 2 : (max_order <= 16) ? 3
		      : (max_order <= 32) ? 4 : (max_order <= 48) ? 5 : (max_order <= 72) ? 6 : 7;
	return (nc - 1) * 8 + oc;
}
#define SETUPK_SORT_KEYS 64

/*
	setupprime: one work-item per prime

	Kernel arguments
	  g_primes        sieve primes from getsegprimes (ulong4): .s0=p, .s1=pinv, .s2=montgomery 1, .s3=montgomery 2
	  g_primecount    [0] primes in this batch, [1] largest batch seen (bounds check)
	  g_setup         output: per-prime setup data
	  g_num_survivors output: per-prime BSGS target counter, cleared here, counted by setupk
	  g_prime_total   running total of sieve primes tested
*/
__kernel void setupprime(
				__global const ulong4 * g_primes,
				__global uint * g_primecount,
				__global ulong * g_setup,
				__global uint * g_num_survivors,
				__global ulong * g_prime_total ) {

	const uint prime_idx = get_global_id(0);
	const uint generated = g_primecount[0];		// can exceed PSIZE if the prime array overflowed
	const uint prime_count = min(generated, (uint)PSIZE);

	if(prime_idx == 0){
		// add primecount to total primecount
		g_prime_total[0] += generated;
		// store largest kernel prime count for array bounds check (host stops if > PSIZE)
		if( generated > g_primecount[1] ){
			g_primecount[1] = generated;
		}
	}

	if(prime_idx >= prime_count) return;

	g_num_survivors[prime_idx] = 0;

	// .s0=p, .s1=pinv, .s2=one, .s3=two
	const ulong4 prime_data = g_primes[prime_idx];
	const ulong p = prime_data.s0;
	const ulong pinv = prime_data.s1;
	const ulong mont_one = prime_data.s2;

	// p | BASE has no solutions.  Only p <= BASE (< 2^31) can divide it, so the modulo is 32-bit:
	// a 64-bit modulo by a variable is a slow software routine on GPUs.  p is odd: -p is at least 3.
	if( p <= BASE && (BASE % (uint)p) == 0 ){
		SI_U32(SI_CLASS_MOD, prime_idx) = 0;
		return;
	}

	// montgomery R^2 = 2^128 mod p, used to convert ordinary values into montgomery form
	// (m_mul(x, r_squared) = x * 2^64 mod p)
	const ulong mont_four = add(prime_data.s3, prime_data.s3, p);
	ulong r_squared = m_sqr(mont_four, p, pinv);
	r_squared = m_sqr(r_squared, p, pinv);
	r_squared = m_sqr(r_squared, p, pinv);
	r_squared = m_sqr(r_squared, p, pinv);
	r_squared = m_sqr(r_squared, p, pinv);	// 4^{2^5} = 2^64
	// montgomerized base b.  Small bases are built from montgomery 1, 2 and 4 with adds, no multiply.
#if BASE == 2
	const ulong mont_base = prime_data.s3;				// montgomerized 2
#elif BASE == 3
	const ulong mont_base = add(mont_one, prime_data.s3, p);	// montgomerized 1+2
#elif BASE == 5
	const ulong mont_base = add(mont_four, mont_one, p);		// montgomerized 4+1
#else
	const ulong mont_base = m_mul((ulong)BASE, r_squared, p, pinv);	// BASE * 2^64 mod p (BASE < 2^64, r_squared < p, so no reduction of BASE is needed)
#endif

	// residue components: Mi = the largest power of q (capped) dividing p-1.  Dividing each Mi out of
	// p-1 leaves E = (p-1)/R.  q = 2 always divides p-1, so it is entry 0.
	ulong cofactor = p - 1;
	ulong smooth_order = 1;			// R = prod(Mi)
	uint num_comp = 0;
	uint comp_q[MAX_ACTIVE_COMPONENTS];
	uint comp_modulus[MAX_ACTIVE_COMPONENTS];
	{
		uint twos = 0;
		while(twos < 6 && (1u << (twos+1)) <= comp_max_power[0] && !((cofactor >> twos) & 1)) ++twos;
		cofactor >>= twos;
		comp_modulus[0] = 1u << twos;
		comp_q[0] = 2;
		smooth_order = 1u << twos;
		num_comp = 1;
	}
	for(int c = 1; c < NUM_COMPONENTS && num_comp < MAX_ACTIVE_COMPONENTS; ++c){
		const uint q_comp = comp_prime[c];
		const ulong qinv = comp_qinv[c], qlim = comp_qlim[c];
		uint modulus = 1;
		while(modulus * q_comp <= comp_max_power[c] && cofactor * qinv <= qlim){
			cofactor *= qinv;		// exact division by q
			modulus *= q_comp;
		}
		if(modulus > 1){
			comp_modulus[num_comp] = modulus;
			comp_q[num_comp] = q_comp;
			smooth_order *= modulus;
			++num_comp;
		}
	}

	// T = b^E, then for each component:  g_i = T^(R/Mi) is a Mi-th root of unity, and its order o_i
	// is found by raising to q until it reaches 1.  A component whose order would make
	// d*o_i*QSUB > 2^31 is left out (removed from the list), which only weakens the filter: the
	// other z_i = z^(R/Mi) are still exact.
	//
	// getsegprimes emits base 2 probable primes, so p can be a composite strong pseudoprime.
	// For prime p, g_i^Mi = b^(p-1) = 1, so 1 is reached within log_q(Mi) steps.  If it is not,
	// p is composite (b^(p-1) != 1): skip it, like p | b.  Every loop here and in setupk must stay
	// bounded for composite p, where the group of units is not cyclic.
	// The components kept are written to the setup buffer as they are found (slot used), g_i and o_i
	// also to comp_gen and comp_ord for the CRT step below.
	const ulong base_to_E = base_pow(cofactor, p, pinv, mont_one, mont_base);
	uint class_mod = 1, class_mod_720 = 1, used = 0, memb_mask = 0;
	ulong comp_gen[MAX_ACTIVE_COMPONENTS];
	uint comp_ord[MAX_ACTIVE_COMPONENTS];
	for(uint c = 0; c < num_comp; ++c){
		const uint modulus = comp_modulus[c];
		const uint q_comp = comp_q[c];
		ulong comp_exp = 1;		// R/Mi, the product of the other Mi
		for(uint c2 = 0; c2 < num_comp; ++c2) if(c2 != c) comp_exp *= comp_modulus[c2];
		const ulong generator = powm(base_to_E, comp_exp, p, pinv, mont_one);
		uint order = 1;
		ulong probe = generator;
		while(probe != mont_one && order < modulus){
			probe = powm(probe, q_comp, p, pinv, mont_one);
			order *= q_comp;
		}
		if(probe != mont_one){
			SI_U32(SI_CLASS_MOD, prime_idx) = 0;	// composite p, not used
			return;
		}
		if(c && (ulong)class_mod * order * QSUB > (1ul << 31)) continue;	// left out, D must fit 32 bits
		SI_U32(SI_COMP_MODULUS + used, prime_idx) = modulus;
		SI_U64(SI_COMP_EXP + used, prime_idx) = comp_exp;
		SI_U32(SI_COMP_ORDER + used, prime_idx) = order;
		comp_gen[used] = generator;		// g_i, G_i is written below once d is known
		comp_ord[used] = order;
		if(order < modulus) memb_mask |= 1u << used;
		++used;
		class_mod *= order;
		// gcd(o_i, 720): o_i is a power of q, 720 = 16*9*5
		const uint cls_power = (q_comp == 2) ? 16 : (q_comp == 3) ? 9 : (q_comp == 5) ? 5 : 1;
		class_mod_720 *= (order < cls_power) ? order : cls_power;
	}

	// CRT: with c_i = d/o_i and G_i = g_i^(c_i mod o_i), z_i = g_i^s = G_i^t gives s == t*c_i (mod o_i).
	// n == -s (mod o_i) and n == 0 mod the other o_j are met by c_i*x_i with x_i == -t (mod o_i), so
	// h = sum c_i*((o_i - t) mod o_i) mod d.  c_i mod o_i is invertible (the o_j are coprime), so G_i
	// also has order o_i and the discrete log stays below o_i.
	for(uint c = 0; c < used; ++c){
		const uint order = comp_ord[c];
		const uint crt = class_mod / order;
		SI_U32(SI_COMP_CRT + c, prime_idx) = crt;
		SI_U64(SI_COMP_GENERATOR + c, prime_idx) = (order > 1) ? powm(comp_gen[c], crt % order, p, pinv, mont_one) : comp_gen[c];
	}

	// subsequence constants, the same for every k of this prime
	const uint n_sub = QSUB / gcd32(class_mod, QSUB);			// D/d
	const uint cls_mod = class_mod_720 / gcd32(class_mod_720, QSUB) * QSUB;	// G = lcm(gcd(d,720), QSUB)
	const uint nmin_mod_d = NMIN % class_mod;

	// b^-1 = (1 + j*p)/b with j == -p^-1 (mod b): 1 + j*p is a multiple of b and (1 + j*p)/b < p.
	// Written as j*(p/b) + (j*(p mod b) + 1)/b to stay in 64 bits.
	const uint p_mod_base = (uint)(p % BASE);
	const uint j_inv = (BASE - modinv32(p_mod_base, BASE)) % BASE;
	const ulong base_inv = (ulong)j_inv * (p / BASE) + ((ulong)j_inv * p_mod_base + 1) / BASE;
	const ulong mont_base_inv = m_mul(base_inv, r_squared, p, pinv);

	SI_U64(SI_P, prime_idx) = p;
	SI_U64(SI_PINV, prime_idx) = pinv;
	SI_U64(SI_MONT_ONE, prime_idx) = mont_one;
	SI_U64(SI_R_SQUARED, prime_idx) = r_squared;
	SI_U64(SI_MONT_BASE, prime_idx) = mont_base;
	SI_U64(SI_COFACTOR, prime_idx) = cofactor;			// E
	SI_U64(SI_SMOOTH_ORDER, prime_idx) = smooth_order;
	SI_U64(SI_BASE_TO_NMIN, prime_idx) = base_pow(NMIN, p, pinv, mont_one, mont_base);		// b^NMIN
	SI_U64(SI_CLASS_BASE, prime_idx) = base_pow(class_mod, p, pinv, mont_one, mont_base);	// b^d
	SI_U64(SI_CLASS_BASE_INV, prime_idx) = powm(mont_base_inv, class_mod, p, pinv, mont_one);	// b^-d
	SI_U32(SI_CLASS_MOD, prime_idx) = class_mod;
	SI_U32(SI_NUM_COMP, prime_idx) = used;
	SI_U32(SI_MEMB_MASK, prime_idx) = memb_mask;
	SI_U32(SI_N_SUB, prime_idx) = n_sub;
	SI_U32(SI_CLS_MOD, prime_idx) = cls_mod;
	SI_U32(SI_CLS_OFF, prime_idx) = divoff[cls_mod];
	SI_U32(SI_RES_STEP, prime_idx) = class_mod % cls_mod;
	SI_U32(SI_NMIN_MOD_CLS, prime_idx) = NMIN % cls_mod;
	SI_U32(SI_NMIN_NEG_MOD_D, prime_idx) = nmin_mod_d ? class_mod - nmin_mod_d : 0;
	{
		uint max_order = 0;
		for(uint c = 0; c < used; ++c) max_order = max(max_order, comp_ord[c]);
		SI_U32(SI_SORT_KEY, prime_idx) = setupk_sort_key(used, max_order);
	}
}


// g_kcnt / g_tbase: no targets (or no record)
#define KCNT_NONE 0xFFFFFFFFu

// Subsequences of the class n == h (mod d) of one k, shared by setupk (counting) and setuptargets.
// The BSGS runs in base b^D, D = lcm(d, QSUB).  The class splits into D/d subsequences
// n = NMIN + hoff + j*d + D*u, 0 <= j < D/d (no wrap, since hoff + j*d < D).  Subsequence j is kept
// only if it starts in range (hoff + j*d <= NMAX - NMIN) and its class mod G = gcd(D,720) =
// lcm(gcd(d,720), QSUB) has remaining terms: bit cls_off + res_j of the k's class bitmap, with
// res_j = (NMIN + hoff + j*d) mod G = res_0 + j*(d mod G) mod G.  The per-prime parts (D/d, G,
// cls_off, d mod G, NMIN mod G) come from setupprime.
// QSUB = 1 is the plain class density check (one subsequence, G = gcd(d,720)).

// res_0 = (NMIN + hoff) mod G
STATIC_INLINE uint subseq_res0(__global const ulong *g_setup, uint prime_idx, uint class_offset){
	const uint cls_mod = SI_U32(SI_CLS_MOD, prime_idx);
	uint res = class_offset % cls_mod + SI_U32(SI_NMIN_MOD_CLS, prime_idx);
	return (res >= cls_mod) ? res - cls_mod : res;
}

/*
	setupk: work-groups of up to SETUPK_MAX_LS work-items, each testing SETUPK_PAIRS (prime, k) pairs, prime-major:
	pair = prime_idx*KCOUNT + k_idx, work-group g covers pairs [g*SETUPK_PAIRS*LS, (g+1)*SETUPK_PAIRS*LS).

	Phase 1 (cheap, every pair): k mod p and the quadratic character test.  About half the pairs are
	rejected there.  Rejected lanes would sit idle in a warp that still runs the K'^E powmod for
	the others (with one pair per lane every warp ran it, at about 50% of its lanes), so the
	pairs that pass are packed into a local list first.
	Phase 2 (the list): K'^E, the residue class and the subsequence count, one list entry per lane
	at a time, so the powmods run on full warps.  The list is sorted by work (see setupk_sort_key)
	and taken heaviest first from a local counter: a warp that finishes early takes the next
	entries, so the warps of a work-group finish at about the same time (a fixed split left most
	warps waiting at the final barrier for the slowest one).

	Kernel arguments
	  g_primecount    [0] primes in this batch
	  g_setup         per-prime setup data from setupprime
	  g_num_survivors per-prime target counter S: each (prime, k) reserves its targets' slots 0..S-1 here
	  g_kcnt          output, one entry per (prime, k): .x = class_offset (hoff of subsequence 0) and
	                  the k's number of targets, packed (KCNT_PACK), or KCNT_NONE if the k has no
	                  targets, .y = its first slot.  setuptargets writes the targets once setuprecord
	                  has placed the prime's S targets in the target pool.
	  g_class_bits    per k bitmap: does residue class n mod g (g | 720) contain any remaining terms
	  g_lsym          per k quadratic character tables (see kprime_character)
	  g_check         work checksum {lo, hi}: every searched prime p and every K'^E (pairs that pass the
	                  quadratic character test) is hashed and added
*/
#define SETUPK_MAX_LS 256		// the host caps setupk's local size at this
#define SETUPK_PAIRS 4			// (prime, k) pairs tested per work-item: about two pass per work-item
#define SETUPK_CHAR_POS 0x80000000u	// list entry: pair index, top bit set if (K'/p) = +1

// Phase 1 for one pair: the quadratic character shortcut.  Returns the list entry (pair index,
// SETUPK_CHAR_POS if (K'/p) = +1) if the pair needs the K'^E powmod, else KCNT_NONE.
// Each g_kcnt entry is written exactly once in setupk: KCNT_NONE by setupk_test for a rejected pair,
// or the result of setupk_class in phase 2 for a listed pair.  Phase 2 runs the pair on another
// work-item, so writing it in both phases would race across the local-memory-only barrier.
// For prime p (Euler's criterion; for a composite p, see the top of this file, the test can be wrong):
// K'*b^n == 1 needs (K'/p)*(b/p)^n == 1.  b is a quadratic residue iff the 2-component generator
// g_1 = b^((p-1)/M1) has order o_1 < M1 (then (b/p) = g_1^(M1/2) = 1).  So if (b/p) = 1 the k needs
// (K'/p) = 1, and if (b/p) = -1 then (K'/p) gives the parity of n, which must still have terms.
// Everything rejected here would be rejected by the residue class and subsequence checks, only at the
// cost of the powmod.
STATIC_INLINE uint setupk_char(uint pair, uint prime_idx, __global const ulong *g_setup,
		 __global const uint *g_class_bits, __global const uint *g_lsym, ulong *check){
	const uint k_idx = pair - prime_idx * KCOUNT;
	if(!SI_U32(SI_CLASS_MOD, prime_idx)) return KCNT_NONE;	// prime not used
	const ulong p = SI_U64(SI_P, prime_idx);
	if(k_idx == 0) *check += ck_mix(p);	// checksum: every prime that is searched, once
	const int k_signed = klist[k_idx];
	const uint k_abs = (uint)((k_signed < 0) ? -k_signed : k_signed);
	// 64-bit modulo by a variable is a slow software routine on GPUs: only small p (p <= k) needs it
	const ulong k_abs_mod_p = (p > k_abs) ? (ulong)k_abs : (ulong)k_abs % p;
	if(!k_abs_mod_p) return KCNT_NONE;	// p | k, no solutions
	const int character = kprime_character(k_idx, k_abs_mod_p, k_signed, p, g_lsym);
	if(SI_U32(SI_COMP_ORDER + 0, prime_idx) < SI_U32(SI_COMP_MODULUS + 0, prime_idx)){
		if(character < 0) return KCNT_NONE;		// b is a QR, K' is not
	}
	else{
		const uint parity_bit = divoff[2] + ((character > 0) ? 0 : 1);	// n even iff (K'/p) = 1
		if( !((g_class_bits[k_idx*CLSW + (parity_bit >> 5)] >> (parity_bit & 31)) & 1) ) return KCNT_NONE;
	}
	return pair | ((character > 0) ? SETUPK_CHAR_POS : 0u);
}

// g_kcnt .x of a k with targets: its class_offset and its number of targets (kept subsequences),
// class_offset*QSUB + count-1.  count <= D/d <= QSUB and d*QSUB <= 2^31 (setupprime leaves out the
// components that would make D exceed 32 bits), so this is below 2^31 and never KCNT_NONE.
#define KCNT_PACK(class_offset, count)	((class_offset) * (uint)QSUB + ((count) - 1))
#define KCNT_OFFSET(x)			((x) / (uint)QSUB)
#define KCNT_COUNT(x)			((x) % (uint)QSUB + 1)

// g_kcnt entry of a k with no targets
STATIC_INLINE uint2 kcnt_none(void){
	uint2 none;
	none.x = KCNT_NONE;
	none.y = 0;
	return none;
}

// Phase 1 for one pair: setupk_char, and KCNT_NONE into g_kcnt if the pair is rejected.
STATIC_INLINE uint setupk_test(uint pair, uint prime_count, __global const ulong *g_setup, __global uint2 *g_kcnt,
		 __global const uint *g_class_bits, __global const uint *g_lsym, ulong *check){
	const uint prime_idx = pair / KCOUNT;
	if(prime_idx >= prime_count) return KCNT_NONE;
	const uint entry = setupk_char(pair, prime_idx, g_setup, g_class_bits, g_lsym, check);
	if(entry == KCNT_NONE) g_kcnt[pair] = kcnt_none();
	return entry;
}

// Phase 2 for one list entry: residue class n == h (mod d) of the k, its subsequences that have
// terms, and the reservation of their target slots.  Returns the pair's g_kcnt entry (kcnt_none() if
// the k has no targets), which the caller writes.
STATIC_INLINE uint2 setupk_class(uint entry, __global const ulong *g_setup, __global uint *g_num_survivors,
		  __global const uint *g_class_bits, ulong *check){
	const uint pair = entry & ~SETUPK_CHAR_POS;
	const uint prime_idx = pair / KCOUNT;
	const uint k_idx = pair - prime_idx * KCOUNT;
	const uint class_mod = SI_U32(SI_CLASS_MOD, prime_idx);
	const ulong p = SI_U64(SI_P, prime_idx), pinv = SI_U64(SI_PINV, prime_idx), mont_one = SI_U64(SI_MONT_ONE, prime_idx);
	const ulong smooth_order = SI_U64(SI_SMOOTH_ORDER, prime_idx);

	// K' = -c*k.  c=+1 (k_signed>0) -> K' = -k ; c=-1 (k_signed<0) -> K' = k
	const int k_signed = klist[k_idx];
	const uint k_abs = (uint)((k_signed < 0) ? -k_signed : k_signed);
	const ulong k_abs_mod_p = (p > k_abs) ? (ulong)k_abs : (ulong)k_abs % p;
	const ulong kprime = (k_signed > 0) ? p - k_abs_mod_p : k_abs_mod_p;
	const ulong kprime_mont = m_mul(kprime, SI_U64(SI_R_SQUARED, prime_idx), p, pinv);

	// z = K'^E.  When R == 2 only the quadratic character of K' is needed, z = (K'/p) (for prime p,
	// by Euler's criterion; for a composite p the table's Jacobi symbol is used all the same).
	ulong kprime_pow_E;
	if(smooth_order == 2){
		kprime_pow_E = (entry & SETUPK_CHAR_POS) ? mont_one : p - mont_one;
	}
	else{
		kprime_pow_E = powm_w3(kprime_mont, SI_U64(SI_COFACTOR, prime_idx), p, pinv, mont_one);
	}
	// checksum: z = K'^E of every (prime, k) pair that passed the quadratic character test
	*check += ck_mix(kprime_pow_E + p + ((ulong)k_idx << 48));

	// hoff = (h - NMIN) mod d, built up as (-NMIN) + sum c_i*x_i mod d (see setupprime).  Each term is
	// below d and so is the sum before the subtract, and 2d <= 2^32.
	uint class_offset = SI_U32(SI_NMIN_NEG_MOD_D, prime_idx);
	const uint num_comp = SI_U32(SI_NUM_COMP, prime_idx);
	const uint memb_mask = SI_U32(SI_MEMB_MASK, prime_idx);
	for(uint c = 0; c < num_comp; ++c){
		const ulong comp_exp = SI_U64(SI_COMP_EXP + c, prime_idx);
		const ulong z_comp = (comp_exp == 1) ? kprime_pow_E
					: powm(kprime_pow_E, comp_exp, p, pinv, mont_one);	// z_i = z^(R/Mi)
		const uint comp_order = SI_U32(SI_COMP_ORDER + c, prime_idx);
		if(comp_order == 1){
			// b is a Mi-th power residue, K' must be too
			if(z_comp != mont_one) return kcnt_none();
			continue;
		}
		// z_i must be in the subgroup generated by g_i.  For o_i = Mi that holds for every prime p
		// (z_i^Mi = K'^(p-1) = 1), so the powmod is only needed when o_i < Mi.
		if( ((memb_mask >> c) & 1) && powm(z_comp, comp_order, p, pinv, mont_one) != mont_one ) return kcnt_none();
		// discrete log: step G_i until it reaches z_i, t < o_i <= max(64, COMP_MAX_PRIME).
		// Bounded: for composite p (a base 2 strong pseudoprime from getsegprimes) z_i may not be a
		// power of G_i, and then it is never reached.  Then this k has no class.
		const ulong generator = SI_U64(SI_COMP_GENERATOR + c, prime_idx);
		ulong gen_power = mont_one;
		uint t = 0;
		while(t < comp_order && gen_power != z_comp){
			gen_power = m_mul(gen_power, generator, p, pinv);
			++t;
		}
		if(t == comp_order) return kcnt_none();		// not a power of G_i: only possible for composite p
		// K'*b^n == 1 needs n == -s (mod o_i), s = t*c_i: the term c_i*((o_i - t) mod o_i) of h
		if(t){
			class_offset += SI_U32(SI_COMP_CRT + c, prime_idx) * (comp_order - t);
			if(class_offset >= class_mod) class_offset -= class_mod;
		}
	}

	// first candidate n = NMIN + hoff, hoff < d
	if(class_offset > NMAX - NMIN) return kcnt_none();	// no n of the class in range (d can exceed the n range)

	// count the subsequences first, to reserve their slots with one atomic
	__global const uint *cls = g_class_bits + k_idx*CLSW;
	const uint n_sub = SI_U32(SI_N_SUB, prime_idx), cls_mod = SI_U32(SI_CLS_MOD, prime_idx), cls_off = SI_U32(SI_CLS_OFF, prime_idx), res_step = SI_U32(SI_RES_STEP, prime_idx);
	uint count = 0;
	uint res = subseq_res0(g_setup, prime_idx, class_offset);
	for(uint j = 0, hoff = class_offset; j < n_sub && hoff <= NMAX - NMIN; ++j, hoff += class_mod){
		const uint bit = cls_off + res;
		count += (cls[bit >> 5] >> (bit & 31)) & 1;
		res += res_step;
		if(res >= cls_mod) res -= cls_mod;
	}
	if(!count) return kcnt_none();
	uint2 e;
	e.x = KCNT_PACK(class_offset, count);
	e.y = atomic_add(&g_num_survivors[prime_idx], count);
	return e;
}

__kernel void setupk(
				__global uint * g_primecount,
				__global const ulong * g_setup,
				__global uint * g_num_survivors,
				__global uint2 * g_kcnt,
				__global const uint * g_class_bits,
				__global const uint * g_lsym,
				__global uint * g_check ) {

	LOCAL uint l_list[SETUPK_PAIRS * SETUPK_MAX_LS];	// pairs that need the powmod
	LOCAL uint l_sorted[SETUPK_PAIRS * SETUPK_MAX_LS];	// the same, by sort key
	LOCAL uint l_key_pos[SETUPK_SORT_KEYS];			// pairs per key, then the first position of each key
	LOCAL uint l_count;
	LOCAL uint l_next;					// phase 2: the next list position to take
	LOCAL uint l_check[2];					// this work-group's checksum {lo, hi}
	ulong check = 0;					// this work-item's checksum

	const uint lid = get_local_id(0);
	const uint ls = get_local_size(0);
	const uint first_pair = get_group_id(0) * (SETUPK_PAIRS * ls);
	const uint prime_count = min(g_primecount[0], (uint)PSIZE);

	if(lid == 0){ l_count = 0; l_next = 0; l_check[0] = 0; l_check[1] = 0; }
	for(uint k = lid; k < SETUPK_SORT_KEYS; k += ls) l_key_pos[k] = 0;
	barrier(CLK_LOCAL_MEM_FENCE);

	// phase 1: pairs first_pair + lid, + ls, ...  No return before the barrier.
	for(uint i = 0; i < SETUPK_PAIRS; ++i){
		const uint entry = setupk_test(first_pair + i*ls + lid, prime_count, g_setup, g_kcnt, g_class_bits, g_lsym, &check);
		if(entry != KCNT_NONE) l_list[atomic_inc(&l_count)] = entry;
	}
	barrier(CLK_LOCAL_MEM_FENCE);		// orders l_list and l_count only: no g_kcnt entry is written in both phases

	// the list sorted by the primes' sort keys (counting sort, the order within a key is arbitrary):
	// work-item lid has entries lid, lid+ls, ... (count <= SETUPK_PAIRS*ls)
	const uint count = l_count;
	uint key[SETUPK_PAIRS], rank[SETUPK_PAIRS];
	for(uint i = 0; i < SETUPK_PAIRS; ++i){
		const uint e = lid + i*ls;
		if(e < count){
			key[i] = SI_U32(SI_SORT_KEY, (l_list[e] & ~SETUPK_CHAR_POS) / KCOUNT);
			rank[i] = atomic_inc(&l_key_pos[key[i]]);
		}
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	if(lid == 0){
		uint sum = 0;
		for(uint k = 0; k < SETUPK_SORT_KEYS; ++k){ const uint c = l_key_pos[k]; l_key_pos[k] = sum; sum += c; }
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	for(uint i = 0; i < SETUPK_PAIRS; ++i){
		const uint e = lid + i*ls;
		if(e < count) l_sorted[l_key_pos[key[i]] + rank[i]] = l_list[e];
	}
	barrier(CLK_LOCAL_MEM_FENCE);

	// phase 2: the sorted list, heaviest keys first.  Positions are taken from a local counter, so a
	// warp whose pairs finish early takes more of them (the lanes of a warp take neighbouring
	// positions, which have about the same work) and the work-group's warps finish together.
	while(true){
		const uint i = atomic_inc(&l_next);
		if(i >= count) break;
		const uint entry = l_sorted[count - 1 - i];
		g_kcnt[entry & ~SETUPK_CHAR_POS] = setupk_class(entry, g_setup, g_num_survivors, g_class_bits, &check);
	}

	// checksum: work-items into the work-group sum, then one global add per work-group
	ck_add_local(l_check, check);
	barrier(CLK_LOCAL_MEM_FENCE);
	if(lid == 0) ck_add_global(g_check, ((ulong)l_check[1] << 32) | l_check[0]);
}


/*
	setuptargets: after setuprecord, work-groups of up to SETUPT_MAX_LS work-items, each testing SETUPT_PAIRS
	(prime, k) pairs, prime-major like setupk.  Writes the BSGS targets of each k that has any into the
	prime's block of the target pool: g_kd[g_tbase[prime] + slot], slots from setupk.

	Only about a fifth of the pairs have targets.  With one pair per work-item nearly every warp held
	one and ran its b^hoff powmod and b^d steps at a fifth of its lanes, so the pairs with targets are
	packed into a local list first (as in setupk) and the list is processed one pair per lane and round.

	Kernel arguments
	  g_primecount    [0] primes in this batch
	  g_setup         per-prime setup data from setupprime
	  g_kcnt          per (prime, k) class_offset and number of targets (KCNT_PACK) and first slot, from setupk
	  g_tbase         per prime: start of its targets in g_kd, or KCNT_NONE (no record), from setuprecord
	  g_kd            output: the target pool, S entries per prime record, giant reads rec.toff
	  g_class_bits    per k bitmap: does residue class n mod g (g | 720) contain any remaining terms
*/
#define SETUPT_MAX_LS 256		// the host caps setuptargets' local size at this
#define SETUPT_PAIRS 4			// (prime, k) pairs tested per work-item: about 0.85 have targets per work-item

// Writes the targets of one pair that has them (and a prime record)
STATIC_INLINE void setuptargets_pair(uint pair, __global const ulong *g_setup, __global const uint2 *g_kcnt,
		       __global const uint *g_tbase, __global kd *g_kd, __global const uint *g_class_bits){
	const uint prime_idx = pair / KCOUNT;
	const uint k_idx = pair - prime_idx * KCOUNT;
	const uint2 e = g_kcnt[pair];
	const uint tbase = g_tbase[prime_idx];

	const ulong p = SI_U64(SI_P, prime_idx), pinv = SI_U64(SI_PINV, prime_idx), mont_one = SI_U64(SI_MONT_ONE, prime_idx);
	const uint class_offset = KCNT_OFFSET(e.x);
	uint remaining = KCNT_COUNT(e.x);	// targets of this k, at least 1 (setupk counted them)
	uint slot = tbase + e.y;

	// K' = -c*k, as in setupk
	const int k_signed = klist[k_idx];
	const uint k_abs = (uint)((k_signed < 0) ? -k_signed : k_signed);
	const ulong k_abs_mod_p = (p > k_abs) ? (ulong)k_abs : (ulong)k_abs % p;
	const ulong kprime = (k_signed > 0) ? p - k_abs_mod_p : k_abs_mod_p;
	const ulong kprime_mont = m_mul(kprime, SI_U64(SI_R_SQUARED, prime_idx), p, pinv);

	__global const uint *cls = g_class_bits + k_idx*CLSW;
	const uint class_mod = SI_U32(SI_CLASS_MOD, prime_idx);
	const uint cls_mod = SI_U32(SI_CLS_MOD, prime_idx), cls_off = SI_U32(SI_CLS_OFF, prime_idx), res_step = SI_U32(SI_RES_STEP, prime_idx);

	const uint res0 = subseq_res0(g_setup, prime_idx, class_offset);

	// BSGS target of subsequence j: K' * b^(NMIN+hoff+j*d).  The giant kernel solves target * B^u == 1.
	ulong target = m_mul(kprime_mont, SI_U64(SI_BASE_TO_NMIN, prime_idx), p, pinv);
	target = m_mul(target, base_pow(class_offset, p, pinv, mont_one, SI_U64(SI_MONT_BASE, prime_idx)), p, pinv);
	uint res = res0;
	for(uint j = 0, hoff = class_offset; ; ++j, hoff += class_mod){
		const uint bit = cls_off + res;
		if( (cls[bit >> 5] >> (bit & 31)) & 1 ){
			kd out = { target, k_idx, hoff };
			g_kd[slot] = out;
			++slot;
			if(--remaining == 0) break;		// the k's last kept subsequence: no b^d steps past it
		}
		target = m_mul(target, SI_U64(SI_CLASS_BASE, prime_idx), p, pinv);	// times b^d
		res += res_step;
		if(res >= cls_mod) res -= cls_mod;
	}
}

__kernel void setuptargets(
				__global uint * g_primecount,
				__global const ulong * g_setup,
				__global const uint2 * g_kcnt,
				__global const uint * g_tbase,
				__global kd * g_kd,
				__global const uint * g_class_bits ) {

	LOCAL uint l_list[SETUPT_PAIRS * SETUPT_MAX_LS];	// pairs that have targets
	LOCAL uint l_count;

	const uint lid = get_local_id(0);
	const uint ls = get_local_size(0);
	const uint first_pair = get_group_id(0) * (SETUPT_PAIRS * ls);
	const uint prime_count = min(g_primecount[0], (uint)PSIZE);

	if(lid == 0) l_count = 0;
	barrier(CLK_LOCAL_MEM_FENCE);

	// phase 1: pairs first_pair + lid, + ls, ...  No return before the barrier.
	for(uint i = 0; i < SETUPT_PAIRS; ++i){
		const uint pair = first_pair + i*ls + lid;
		const uint prime_idx = pair / KCOUNT;
		if(prime_idx >= prime_count) continue;
		if(g_kcnt[pair].x == KCNT_NONE) continue;		// no targets for this k
		if(g_tbase[prime_idx] == KCNT_NONE) continue;		// no record (pool full, the host stops)
		l_list[atomic_inc(&l_count)] = pair;
	}
	barrier(CLK_LOCAL_MEM_FENCE);

	// phase 2: the packed list
	const uint count = l_count;
	for(uint i = lid; i < count; i += ls){
		setuptargets_pair(l_list[i], g_setup, g_kcnt, g_tbase, g_kd, g_class_bits);
	}
}


/*
	setuprecord: one work-item per prime

	Kernel arguments
	  g_primecount    [0] primes in this batch, [3] number of prime records written (output slot counter)
	  g_setup         per-prime setup data from setupprime
	  g_num_survivors S per prime (number of BSGS targets), from setupk
	  g_tbase         output: start of the prime's S targets in the target pool, or KCNT_NONE
	  g_prec          output: one record per prime that has at least one BSGS target
	  TPOOL           target pool size (entries of g_kd, compile time define).  Blocks are taken with one local atomic per
	                  prime and one global atomic per work-group (g_primecount[7]); g_primecount[8]
	                  keeps the peak, which the host checks against TPOOL.
*/
__kernel void setuprecord(
				__global uint * g_primecount,
				__global const ulong * g_setup,
				__global const uint * g_num_survivors,
				__global uint * g_tbase,
				__global prec * g_prec ) {

	LOCAL uint l_count;
	LOCAL uint l_base;

	const uint prime_idx = get_global_id(0);
	const uint lid = get_local_id(0);

	// targets of this prime, 0 if it has no record.  No return before the barriers below.
	const bool in_batch = prime_idx < min(g_primecount[0], (uint)PSIZE);
	uint num_survivors = 0;
	if(in_batch && SI_U32(SI_CLASS_MOD, prime_idx)) num_survivors = g_num_survivors[prime_idx];

	// a block of the target pool for each prime: one local atomic per prime, one global per work-group
	if(lid == 0) l_count = 0;
	barrier(CLK_LOCAL_MEM_FENCE);
	const uint offset = num_survivors ? atomic_add(&l_count, num_survivors) : 0;
	barrier(CLK_LOCAL_MEM_FENCE);
	if(lid == 0){
		uint base = 0;
		if(l_count){
			base = atomic_add(&g_primecount[7], l_count);
			atomic_max(&g_primecount[8], base + l_count);	// peak use, the host checks it against TPOOL
		}
		l_base = base;
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	// The host keeps psize * TMAX below 2^32, so the pool counter and these sums cannot wrap; the
	// test is written without the sum tbase + num_survivors all the same.
	const uint tbase = l_base + offset;
	const bool fits = num_survivors && tbase <= TPOOL && num_survivors <= TPOOL - tbase;
	if(in_batch) g_tbase[prime_idx] = fits ? tbase : KCNT_NONE;
	if(!fits) return;			// no targets, or the pool is full (the host stops with an error)

	const uint class_mod = SI_U32(SI_CLASS_MOD, prime_idx);

	const ulong p = SI_U64(SI_P, prime_idx), pinv = SI_U64(SI_PINV, prime_idx), mont_one = SI_U64(SI_MONT_ONE, prime_idx);

	// BSGS base B = b^D, D = lcm(d, QSUB) = d * (D/d)
	const uint n_sub = SI_U32(SI_N_SUB, prime_idx);
	const uint big_mod = class_mod * n_sub;

	// choose baby/giant steps
	const uint n_range = (uint)NMAX - (uint)NMIN + 1u;	// up to 2^31 (NMIN 0, NMAX 2^31-1)
	const uint num_u = (n_range + big_mod - 1) / big_mod;	// number of u values per target
	// The plan (m, M) uses the fixed PLAN_LS and PLAN_MAXM, not the giant kernel's local size, so
	// every device computes the same baby and giant steps for this prime (they are in the checksum).
	// The giant kernel runs any m with its own local size.
	const uint m_cap = (num_u < PLAN_MAXM) ? num_u : PLAN_MAXM;	// hash table capacity limit
	const uint max_baby_rounds = (m_cap + PLAN_LS - 1) / PLAN_LS;
	uint baby_steps = m_cap, giant_steps = (num_u + m_cap - 1) / m_cap;
	ulong best_cost = 0xffffffffffffffffUL;
	// parallel time model: baby rounds * CB + giant rounds * CG, where a "round" is one insert
	// (baby) or one multiply and lookup (giant) by every work-item of a PLAN_LS work-group, and m is
	// tried in multiples of PLAN_LS.  The giant kernel cuts the S*M (target, giant step) pairs into
	// equal chunks, so the plan counts ceil(S*M/PLAN_LS) giant rounds.  subseq.cpp (bsgs_cost) uses
	// the same model to choose QSUB.
	// The giant kernel counts the pairs in 32 bits and rounds them up to whole chunks per work-item,
	// so an m is used only if S*M < 2^31.  With S <= KCOUNT*(D/d), num_u <= 2^31/D + 1, the largest m
	// (m_cap, tried last) has S*M <= KCOUNT*(2^31/PLAN_MAXM + 2*720) < 2^31 (static_assert in
	// cl_sieve.cpp), so a plan is always found.  Skipping an m only removes one way of splitting the
	// work between baby and giant steps: every m covers all num_u values of u.
	for(uint baby_rounds = 1; baby_rounds <= max_baby_rounds; ++baby_rounds){
		uint m = baby_rounds * PLAN_LS;
		if(m > m_cap) m = m_cap;
		const uint M = (num_u + m - 1) / m;
		const ulong pairs = (ulong)num_survivors * M;
		if(pairs > 0x7FFFFFFFUL) continue;
		const ulong giant_rounds = (pairs + PLAN_LS - 1) / PLAN_LS;
		const ulong cost = (ulong)baby_rounds * CB + giant_rounds * CG;
		if(cost < best_cost){
			best_cost = cost;
			baby_steps = m;
			giant_steps = M;
		}
	}

	prec rec;
	rec.p = p;
	rec.q = pinv;
	rec.one = mont_one;
	rec.binv = (n_sub == 1) ? SI_U64(SI_CLASS_BASE_INV, prime_idx)
		 : powm(SI_U64(SI_CLASS_BASE_INV, prime_idx), n_sub, p, pinv, mont_one);			// B^-1 = (b^-d)^(D/d)
	rec.bm = base_pow((ulong)big_mod * baby_steps, p, pinv, mont_one, SI_U64(SI_MONT_BASE, prime_idx));	// B^m = b^(D*m), one giant step
	// B^-16 and B^(16m): the giant kernel builds its start power tables from them (4 squarings each)
	rec.binv16 = rec.binv;
	rec.bm16 = rec.bm;
	for(uint i = 0; i < 4; ++i){ rec.binv16 = m_sqr(rec.binv16, p, pinv); rec.bm16 = m_sqr(rec.bm16, p, pinv); }
	rec.d = big_mod;						// n = NMIN + hoff + D*u
	rec.m = baby_steps;
	rec.M = giant_steps;
	rec.S = num_survivors;
	rec.toff = tbase;			// start of the targets in g_kd
	rec.pad = 0;
	g_prec[atomic_inc(&g_primecount[3])] = rec;
}

