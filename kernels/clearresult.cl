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

		g_sum[0] = 0;		// total primecount between checkpoints
		g_check[0] = 0;		// work checksum between checkpoints {lo, hi}
		g_check[1] = 0;
	}

}

