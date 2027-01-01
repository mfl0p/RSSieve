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

	clearn.cl - Bryan Little, Nov 30 2026

	Clears the per-segment counters.  Until a factor array overflow (g_primecount[9], set by the
	giant kernel), it also records the segment's start as the rollback point: the segment's first p,
	and the factor count, the count of factors of terms not in the bitmap, the prime total and the
	work checksum at its start.  After an overflow the rollback point stays at the start of the
	segment that overflowed, and the host resumes the sieve from there (see getResults).

*/

__kernel void clearn(__global uint *g_primecount, __global const ulong *g_sum, __global const uint *g_check, ulong seg_p){

	const uint i = get_global_id(0);

	if(i==0){
		g_primecount[0]=0;	// count from the prp generator
		g_primecount[3]=0;	// number of BSGS prime records written by setuprecord
		g_primecount[4]=0;	// giant kernel work queue position
		g_primecount[7]=0;	// target pool position (setuprecord)
		if(g_primecount[9] == 0){
			g_primecount[5]=g_primecount[2];	// factor count at segment start, for clearfactors
			g_primecount[10]++;			// segments started since clearresult, this one included
			g_primecount[11]=(uint)seg_p;		// the segment's first p
			g_primecount[12]=(uint)(seg_p >> 32);
			g_primecount[13]=g_primecount[6];	// factors of terms not in the bitmap
			const ulong sum = g_sum[0];		// prime total
			g_primecount[14]=(uint)sum;
			g_primecount[15]=(uint)(sum >> 32);
			g_primecount[16]=g_check[0];		// work checksum {lo, hi}
			g_primecount[17]=g_check[1];
		}
	}
}

