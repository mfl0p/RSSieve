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

	getsegprimes.cl - Bryan Little, Nov 30 2026

	generate a segment of 2-PRPs to test

	Generates a list of base 2 probable primes.  These are "industrial grade primes" requiring ~7 times
	fewer calculations than testing for primality.  This way we can quickly find candidate primes.
	The test is compute bound, which suits the GPU at larger P.

	The following approach is used:

	1) Each thread is two turns of the mod 30 wheel.  This eliminates any numbers divisible by 2, 3, or 5.

	2) The numbers divisible by the small primes from 7 to 797 are removed with a bit sieve built with
	   arithmetic.  A set bit represents a multiple of the prime among the next 32 odd numbers from the
	   thread's mod 30 wheel starting number P (bit j is P + 2j).  For each prime q the first multiple
	   is at bit j = -P * 2^-1 (mod q): with t = -P mod q, j = t/2 if t is even, else (t+q)/2;
           for q < 32 the bits are a repeating pattern (bits 0, q, 2q, ...) shifted left by j, for q > 32
           there is at most one bit, 1 << j if j < 32.  Since it's a mod 30 wheel only 30 of the positions
           are used.  The resulting uints are bitwise ORed.  The unset bits in the uint represent numbers
           that aren't divisible by any of the primes from 7 to 797. The primes below 800 themselves come
           from addsmallprimes, this kernel starts at 800 or above. No 64-bit modulo per thread: one thread
           per prime computes j0, the first bit of the work-group's first number P0, into local memory.
           A thread starts 60 numbers (30 odd numbers) per local id later, so its first bit is
           j = j0 - 30 * local id (mod q): one modulo, one wrap and the mask. q is a literal in every expression,
           so the modulos compile to multiplies.

	3) Each thread iterates through its bitsieve unit using the mod 30 wheel index increment.  If a bit is
	   not set, the number is stored to local memory using a local memory atomic counter, as a 16 bit
	   offset from P0.  A work-group spans 256 * 60 = 15360 numbers, 4096 of them coprime to 30, so
	   ushort sieved[4096] can never overflow (typically ~1285 survive the sieve to 797).

	4) Packing the numbers in local memory allows all threads to stay busy in the next step, which is performing
	   a base 2 PRP test.  If the number passes the test, it is stored in global memory with an atomic counter along
	   with other constant data that will be used in other kernels.

*/

// count trailing zeros long
// needed because ctz() is undefined in Nvidia and AMD's CL v1.1 implementation
#define __ctzl(_X) \
	63u - clz(_X & -_X)

STATIC_INLINE bool strong_prp_two(ulong N, ulong q, ulong one, ulong two, ulong nmo){
	int t = __ctzl( (N-1) );
	ulong exp = N >> t;
	// exponent bits after the leading one, left aligned: the next bit is the sign bit
	const uint lz = clz(exp);
	ulong s = (exp << lz) << 1;
	/* If N is prime and N = d*2^t+1, where d is odd, then either
		1.  a^d = 1 (mod N), or
		2.  a^(d*2^s) = -1 (mod N) for some s in 0 <= s < t    */
	ulong a = two;
  	/* r <-- a^d mod N, assuming d odd */
	for(uint nb = 63 - lz; nb; --nb){
		a = m_mul(a,a,N,q);
		if((long)s < 0){
			a = add(a,a,N);
		}
		s <<= 1;
	}
	/* Clause 1. and s = 0 case for clause 2. */
	if(a == one || a == nmo){
		return true;
	}
	/* 0 < s < t cases for clause 2. */
	for(int s = 1; s < t; ++s){
		a = m_mul(a,a,N,q);
		if(a == nmo){
	    		return true;
		}
	}
	return false;
}

// 3 * wheel mod 30
// this way we don't have to check for index wrap around
__constant int wheel[24] = {2, 1, 2, 1, 2, 3, 1, 3, 2, 1, 2, 1, 2, 3, 1, 3, 2, 1, 2, 1, 2, 3, 1, 3};

// small sieve primes 7..797: X(index, prime q, bits 0, q, 2q, ... < 32)
#define GSP_SIEVE_LIST(X) \
	X(  0,   7u, 0x10204081u) X(  1,  11u, 0x00400801u) X(  2,  13u, 0x04002001u) X(  3,  17u, 0x00020001u) \
	X(  4,  19u, 0x00080001u) X(  5,  23u, 0x00800001u) X(  6,  29u, 0x20000001u) X(  7,  31u, 0x80000001u) \
	X(  8,  37u, 0x00000001u) X(  9,  41u, 0x00000001u) X( 10,  43u, 0x00000001u) X( 11,  47u, 0x00000001u) \
	X( 12,  53u, 0x00000001u) X( 13,  59u, 0x00000001u) X( 14,  61u, 0x00000001u) X( 15,  67u, 0x00000001u) \
	X( 16,  71u, 0x00000001u) X( 17,  73u, 0x00000001u) X( 18,  79u, 0x00000001u) X( 19,  83u, 0x00000001u) \
	X( 20,  89u, 0x00000001u) X( 21,  97u, 0x00000001u) X( 22, 101u, 0x00000001u) X( 23, 103u, 0x00000001u) \
	X( 24, 107u, 0x00000001u) X( 25, 109u, 0x00000001u) X( 26, 113u, 0x00000001u) X( 27, 127u, 0x00000001u) \
	X( 28, 131u, 0x00000001u) X( 29, 137u, 0x00000001u) X( 30, 139u, 0x00000001u) X( 31, 149u, 0x00000001u) \
	X( 32, 151u, 0x00000001u) X( 33, 157u, 0x00000001u) X( 34, 163u, 0x00000001u) X( 35, 167u, 0x00000001u) \
	X( 36, 173u, 0x00000001u) X( 37, 179u, 0x00000001u) X( 38, 181u, 0x00000001u) X( 39, 191u, 0x00000001u) \
	X( 40, 193u, 0x00000001u) X( 41, 197u, 0x00000001u) X( 42, 199u, 0x00000001u) X( 43, 211u, 0x00000001u) \
	X( 44, 223u, 0x00000001u) X( 45, 227u, 0x00000001u) X( 46, 229u, 0x00000001u) X( 47, 233u, 0x00000001u) \
	X( 48, 239u, 0x00000001u) X( 49, 241u, 0x00000001u) X( 50, 251u, 0x00000001u) X( 51, 257u, 0x00000001u) \
	X( 52, 263u, 0x00000001u) X( 53, 269u, 0x00000001u) X( 54, 271u, 0x00000001u) X( 55, 277u, 0x00000001u) \
	X( 56, 281u, 0x00000001u) X( 57, 283u, 0x00000001u) X( 58, 293u, 0x00000001u) X( 59, 307u, 0x00000001u) \
	X( 60, 311u, 0x00000001u) X( 61, 313u, 0x00000001u) X( 62, 317u, 0x00000001u) X( 63, 331u, 0x00000001u) \
	X( 64, 337u, 0x00000001u) X( 65, 347u, 0x00000001u) X( 66, 349u, 0x00000001u) X( 67, 353u, 0x00000001u) \
	X( 68, 359u, 0x00000001u) X( 69, 367u, 0x00000001u) X( 70, 373u, 0x00000001u) X( 71, 379u, 0x00000001u) \
	X( 72, 383u, 0x00000001u) X( 73, 389u, 0x00000001u) X( 74, 397u, 0x00000001u) X( 75, 401u, 0x00000001u) \
	X( 76, 409u, 0x00000001u) X( 77, 419u, 0x00000001u) X( 78, 421u, 0x00000001u) X( 79, 431u, 0x00000001u) \
	X( 80, 433u, 0x00000001u) X( 81, 439u, 0x00000001u) X( 82, 443u, 0x00000001u) X( 83, 449u, 0x00000001u) \
	X( 84, 457u, 0x00000001u) X( 85, 461u, 0x00000001u) X( 86, 463u, 0x00000001u) X( 87, 467u, 0x00000001u) \
	X( 88, 479u, 0x00000001u) X( 89, 487u, 0x00000001u) X( 90, 491u, 0x00000001u) X( 91, 499u, 0x00000001u) \
	X( 92, 503u, 0x00000001u) X( 93, 509u, 0x00000001u) X( 94, 521u, 0x00000001u) X( 95, 523u, 0x00000001u) \
	X( 96, 541u, 0x00000001u) X( 97, 547u, 0x00000001u) X( 98, 557u, 0x00000001u) X( 99, 563u, 0x00000001u) \
	X(100, 569u, 0x00000001u) X(101, 571u, 0x00000001u) X(102, 577u, 0x00000001u) X(103, 587u, 0x00000001u) \
	X(104, 593u, 0x00000001u) X(105, 599u, 0x00000001u) X(106, 601u, 0x00000001u) X(107, 607u, 0x00000001u) \
	X(108, 613u, 0x00000001u) X(109, 617u, 0x00000001u) X(110, 619u, 0x00000001u) X(111, 631u, 0x00000001u) \
	X(112, 641u, 0x00000001u) X(113, 643u, 0x00000001u) X(114, 647u, 0x00000001u) X(115, 653u, 0x00000001u) \
	X(116, 659u, 0x00000001u) X(117, 661u, 0x00000001u) X(118, 673u, 0x00000001u) X(119, 677u, 0x00000001u) \
	X(120, 683u, 0x00000001u) X(121, 691u, 0x00000001u) X(122, 701u, 0x00000001u) X(123, 709u, 0x00000001u) \
	X(124, 719u, 0x00000001u) X(125, 727u, 0x00000001u) X(126, 733u, 0x00000001u) X(127, 739u, 0x00000001u) \
	X(128, 743u, 0x00000001u) X(129, 751u, 0x00000001u) X(130, 757u, 0x00000001u) X(131, 761u, 0x00000001u) \
	X(132, 769u, 0x00000001u) X(133, 773u, 0x00000001u) X(134, 787u, 0x00000001u) X(135, 797u, 0x00000001u)
#define GSP_NSIEVE 136		// <= 256, one work-item per prime computes its first bit

// first bit of the work-group's first number P0 on a multiple of q (P0 + 2*j0 == 0 mod q), one thread per prime
#define GSP_J0(I, Q, PAT) \
	if(lid == I){ \
		const uint r = (uint)(P0 % Q); \
		const uint t = (r == 0) ? 0 : Q - r; \
		j0[I] = (t & 1) ? (t + Q) >> 1 : t >> 1; }

// OR the multiples of q among the 32 odd numbers P, P+2, ... P+62 into bitsieve, P = P0 + 60*lid
#define GSP_MASK(I, Q, PAT) { \
	uint j = j0[I] + Q - (lid * 30) % Q;			/* j0 - 30*lid mod q */ \
	if(j >= Q) j -= Q; \
	bitsieve |= (Q < 32) ? ((PAT) << j) : ((j < 32) ? (1u << j) : 0); }

__kernel __attribute__ ((reqd_work_group_size(256, 1, 1))) void getsegprimes(ulong low, ulong high, int wheelidx, __global ulong4 *g_prime, __global uint *g_primecount){

	const uint gid = get_global_id(0);
	const uint lid = get_local_id(0);
	int idx = wheelidx;
	__local ushort sieved[4096];		// offsets P - P0 < 15360, 4096 = every number coprime to 30
	__local uint j0[GSP_NSIEVE];
	__local int count;

	// work-group's first number, P = P0 + 60 * lid (CKOVERFLOW: a wrapped P0 only feeds threads with P = high)
	const ulong P0 = low + (ulong)get_group_id(0) * (60 * 256);
	GSP_SIEVE_LIST(GSP_J0)
	if(lid == 0){
		count = 0;
	}
	barrier(CLK_LOCAL_MEM_FENCE);

	// each thread is 2 turns of the mod 30 wheel
	ulong P = low + (gid * 60);
#ifdef CKOVERFLOW
	if(P < low) P = high;
#endif
	ulong end = P + 60;
	if(end > high) end = high;
#ifdef CKOVERFLOW
	if(end < P) end = high;
#endif
	// sieve small primes to 797
	uint bitsieve = 0;
	GSP_SIEVE_LIST(GSP_MASK)

	while(P < end){
		if( (bitsieve & 1) == 0 ){
			sieved[atomic_inc(&count)] = (ushort)(P - P0);
		}

		int inc = wheel[idx++];
		P += inc*2;
		bitsieve >>= inc;
#ifdef CKOVERFLOW
		if(P < low) P = end;
#endif
	}
	barrier(CLK_LOCAL_MEM_FENCE);

	for(int pos = lid; pos < count; pos += 256){
		ulong p = P0 + sieved[pos];
		ulong q = invert(p);
		ulong one = (-p) % p;
		ulong nmo = p - one;
		ulong two = add(one, one, p);
		if( strong_prp_two(p, q, one, two, nmo) ){
			// .s0=p, .s1=q (p^-1 mod 2^64), .s2=one, .s3=two (montgomery)
			// never write past the prime array, the count still grows so the host reports the overflow
			const uint idx = atomic_inc(&g_primecount[0]);
			if(idx < PSIZE) g_prime[idx] = (ulong4)( p, q, one, two );
		}
	}
}


