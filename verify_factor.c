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

	verify_factor.c

	Bryan Little, Dec 8 2026

*/

#include "verify_factor.h"

uint64_t invert(uint64_t p)
{
	uint64_t p_inv = 1, prev = 0;
	while (p_inv != prev) { prev = p_inv; p_inv *= 2 - p * p_inv; }
	return p_inv;
}


uint64_t m_mul(uint64_t a, uint64_t b, uint64_t p, uint64_t q)
{
	unsigned __int128 res;

	res  = (unsigned __int128)a * b;
	uint64_t ab0 = (uint64_t)res;
	uint64_t ab1 = res >> 64;

	uint64_t m = ab0 * q;

	res = (unsigned __int128)m * p;
	uint64_t mp = res >> 64;

	uint64_t r = ab1 - mp;

	return ( ab1 < mp ) ? r + p : r;
}


uint64_t add(uint64_t a, uint64_t b, uint64_t p)
{
	uint64_t r;

	uint64_t c = (a >= p - b) ? p : 0;

	r = a + b - c;

	return r;
}

/*
// Returns 0 only if p is composite.
//   Otherwise p is a strong probable prime to base a.
bool strong_prp(uint32_t base, uint64_t p, uint64_t q, uint64_t one, uint64_t pmo, uint64_t r2, int t, uint64_t exp, uint64_t curBit)
{
	// If p is prime and p = d*2^t+1, where d is odd, then either
	//	1.  a^d = 1 (mod p), or
	//	2.  a^(d*2^s) = -1 (mod p) for some s in 0 <= s < t

	uint64_t a = m_mul(base,r2,p,q);  // convert base to montgomery form
	const uint64_t mbase = a;

  	// r <-- a^d mod p, assuming d odd
	while( curBit )
	{
		a = m_mul(a,a,p,q);

		if(exp & curBit)
			a = m_mul(a,mbase,p,q);

		curBit >>= 1;
	}

	// Clause 1. and s = 0 case for clause 2.
	if(a == one || a == pmo)
		return true;

	// 0 < s < t cases for clause 2.
	for(int s = 1; s < t; ++s)
	{
		a = m_mul(a,a,p,q);

		if(a == pmo)
	    		return true;
	}


	return false;
}

// prime if the number passes prp test to 7 bases.  good to 2^64
bool isPrime(uint64_t p, uint64_t q, uint64_t one, uint64_t pmo, uint64_t r2)
{
	const uint32_t bases[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};

	if(p % 2==0)
		return false;

	int t = __builtin_ctzll( (p-1) );
	uint64_t exp = p >> t;
	// bit below the leading one of exp.  exp == 1 (p = 3, 5, 17, 257, 65537) has no such bit: a shift
	// by 64 would be undefined, so curBit = 0 and strong_prp computes base^1.
	uint64_t curBit = (exp > 1) ? (0x8000000000000000ULL >> ( __builtin_clzll(exp) + 1 )) : 0;

	for(int i = 0; i < 7; ++i)
	{
		uint32_t base = bases[i];

		// needed for composite bases
		if(base >= p){
			base %= p;
			if(base == 0)
				continue;
		}

		if(!strong_prp(base, p, q, one, pmo, r2, t, exp, curBit))
			return false;
	}

	return true;
}
*/

// 1 if k*b^n+c == p: p is then the term itself, not a proper factor of it.  Only a
// term below 2^64 can equal p.  v grows by a factor b >= 2 each step and the loop stops once it
// passes p - c, so it takes at most 65 steps.
int term_equals_p(uint64_t p, uint32_t k, uint32_t n, int32_t c, uint32_t base)
{
	if(n > 64) return 0;		// k*b^n >= 2^65 > p - c

	const unsigned __int128 target = (unsigned __int128)p - c;	// k*b^n == p - c (p+1 for c = -1)
	unsigned __int128 v = k;

	if(v > target) return 0;

	for(uint32_t i = 0; i < n; ++i)
	{
		v *= base;		// v <= target < 2^65 and b < 2^31: no overflow
		if(v > target) return 0;
	}

	return v == target;
}

//  Returns 1 if p is a valid factor of the term, 0 if not a factor, -1 if p=term
int verify_factor(uint64_t p, uint32_t k, uint32_t n, int32_t c, uint32_t base)
{
	if( term_equals_p(p, k, n, c, base) )
		return -1;

	uint64_t q = invert(p);
	uint64_t one = (-p) % p;
//	uint64_t pmo = p - one;
	uint64_t two = add(one, one, p);
	uint64_t r2 = add(two, two, p);
	for(int i = 0; i < 5; ++i)
		r2 = m_mul(r2, r2, p, q);	// 4^{2^5} = 2^64

	uint64_t mbase = (base==2) ? two : m_mul(base,r2,p,q);

	uint32_t exp = n;
	// bit below the leading one of n.  n == 1 has no such bit: a shift by 32 would be undefined
	// (x86 leaves the value unchanged), so curBit = 0 and a = base^1.
	uint32_t curBit = (exp > 1) ? (0x80000000u >> ( __builtin_clz(exp) + 1 )) : 0;

	uint64_t a = mbase;

	// a = base^n mod P
	while( curBit )
	{
		a = m_mul(a,a,p,q);

		if(exp & curBit){
			a = (base==2) ? add(a,a,p) : m_mul(a,mbase,p,q);
		}

		curBit >>= 1;
	}

	// a = k*base^n mod P, not in montgomery form
	a = m_mul(a,k,p,q);

	if(a == 1 && c == -1){
//		printf("%" PRIu64 " is a factor of %u*%u^%u-1\n",p,k,base,n);
		return 1;
	}
	else if(a == p-1 && c == 1){
//		printf("%" PRIu64 " is a factor of %u*%u^%u+1\n",p,k,base,n);
		return 1;
	}

	return 0;

}




