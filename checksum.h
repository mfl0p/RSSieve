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
	checksum.h - the host part of the work checksum (see README, Checksum)

	The checksum is a 64-bit sum (mod 2^64) of hashed terms, in any order:
	  GPU, hashed with ck_mix (kernels/common.cl) in setupk: every prime p that is searched and every
	    K'^E of a (prime, k) pair that passes the quadratic character test
	  GPU, added as they are (Montgomery residues) in giant: every baby step value B^-j and every
	    giant step value target * B^(m*i) (a prime whose B has order below m does no giant steps:
	    each of its targets instead)
	  host (here): every verified factor written to the factor file
	All of these depend only on the input file, -p, -P and the program, not on the device, the
	local size, the segment size or checkpoints, so two correct runs give the same checksum.
*/
#ifndef CHECKSUM_H
#define CHECKSUM_H

#include <stdint.h>

// splitmix64 finalizer
static inline uint64_t checksum_mix64(uint64_t x){
	x ^= x >> 30;
	x *= 0xBF58476D1CE4E5B9ull;
	x ^= x >> 27;
	x *= 0x94D049BB133111EBull;
	return x ^ (x >> 31);
}

// term of one verified factor p | k*b^n+c (the smallest factor found for the term)
static inline uint64_t checksum_factor(uint64_t p, uint32_t k, uint32_t n, int32_t c){
	return checksum_mix64(p ^ checksum_mix64(((uint64_t)k << 32) | n) ^ ((c > 0) ? 0x5555555555555555ull : 0));
}

#endif
