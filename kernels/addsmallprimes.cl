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

	addsmallprimes.cl - Bryan Little, Nov 30 2026

	generate primes < 800 (getsegprimes sieves with them, so it cannot output them itself)
*/

__kernel void addsmallprimes(ulong low, ulong high, __global ulong4 *g_prime, __global uint *g_primecount){

	const uint gid = get_global_id(0);

	const uint primes[139] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797};

	if(gid >= 139) return;

	ulong p = primes[gid];

	if(p < low || p >= high) return;

	ulong q = invert(p);
	ulong one = (-p) % p;
	ulong two = add(one, one, p);

	// .s0=p, .s1=q (p^-1 mod 2^64), .s2=one, .s3=two (montgomery)
	// never write past the prime array, the count still grows so the host reports the overflow
	const uint idx = atomic_inc(&g_primecount[0]);
	if(idx < PSIZE) g_prime[idx] = (ulong4)( p, q, one, two );

}


