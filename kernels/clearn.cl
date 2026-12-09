/*

	clearn.cl - Bryan Little, Nov 30 2026

	Clears the per-segment counters.

*/

__kernel void clearn(__global uint *primecount){

	const uint i = get_global_id(0);

	if(i==0){
		primecount[0]=0;	// count from the prp generator
		primecount[3]=0;	// number of BSGS prime records written by setuprecord
		primecount[4]=0;	// giant kernel work queue position
		primecount[5]=primecount[2];	// factor count at segment start, for clearfactors
		primecount[7]=0;	// target pool position (setuprecord)
	}
}



