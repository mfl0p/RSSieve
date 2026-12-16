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



