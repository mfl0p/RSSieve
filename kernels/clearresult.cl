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

	clearresult.cl - Bryan Little, Nov 30 2026
	
	clear prime counters, the prime total and the work checksum

*/

__kernel void clearresult(__global uint *g_primecount, __global ulong *g_sum, __global uint *g_check){

	const uint gid = get_global_id(0);

	if(gid == 0){
		g_primecount[1] = 0;	// largest kernel prime count, for overflow checking
		g_primecount[2] = 0;	// # of factors found
		g_primecount[6] = 0;	// # of factors of terms not in the bitmap (not in the input, or already factored)
		g_primecount[8] = 0;	// peak target pool use, for overflow checking
		g_primecount[9] = 0;	// factor array overflow flag (giant), for overflow checking
		g_primecount[10] = 0;	// segments started (clearn)

		g_sum[0] = 0;		// total primecount between checkpoints
		g_check[0] = 0;		// work checksum between checkpoints {lo, hi}
		g_check[1] = 0;
	}

}

