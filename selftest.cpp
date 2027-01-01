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

	selftest.cpp - RSSieve self test (-s)

	Builds a set of input files from fixed seeds (so every run tests the same files), finds the
	factors of each with a CPU reference sieve, then sieves each file on the GPU several ways and
	compares.  Eight files are like the project's: n ranges of 7M to 25M, 10M to 20M, 20M to 30M
	and 50M to 75M, 12 to 78 sequences, presieved so about 0.5% to 1% of the n remain (1M to 10M
	terms), p from 1e6 to the top of 2^64, bases 2, 3, 5, 6 and 2^31-1.  Six are edge cases with
	small n ranges: p from 3 (also with base 2^31-2), k = 1 and k = 2^31-1, n up to 2^31-1, p above
	2^63, and terms equal to a prime or a base 2 strong pseudoprime of the range (test 17, which
	must not report either as a factor).  Three have many sequences: 150 (base 2, n 50M to 55M) and 500 (base 3, n 1M to 3M,
	planted p 1e9), and 512, MAX_SEQUENCES (base 5, small n, p from 3, k up to 10^7 so that most
	k use the Jacobi symbol instead of a quadratic character table).  Every range above 1e9 has
	planted factors, and the first range holds a base 2 strong pseudoprime that the GPU searches
	like a prime.  The runs:

	  A  Q chosen by the model, the driver's largest BSGS local size, the normal segment size
	  B  the same Q, local size 64 and 3001 primes per segment: the factors and the checksum must
	     equal A's (the checksum does not depend on the device or the segments)
	  C  Q = 1 (plain residue classes), or Q = 60 if the model chose Q = 1 for A
	  D  Q = 720 (every subsequence modulus component)
	  E  resume: a run of p up to mid (1000 primes per segment), whose final state is written with
	     write_state as the checkpoint of the whole range at mid+1; a factor line of a later prime
	     and a partly written line are appended to the factor file (as if the program had stopped
	     while writing), and a run of the whole range resumes from the checkpoint at start-up.  It
	     must remove both lines and end with A's factors and checksum, and with the checksum line.
	     Both runs are normal sieves: nothing in the program's loop is changed for the test.

	Every run must report exactly the reference factors: each remaining term's smallest prime
	factor in [pmin, pmax].  A term equal to a prime p of the range is prime: p is not its factor,
	and the term is kept (tests 7 and 17 have such terms).  Every run's checksum must also equal
	the known value for that file and Q (the expected[] table below), so a device that computes any
	baby step, giant step, K'^E or prime differently from the others fails, even if it finds the
	same factors.

	Ranges at large p have "planted" factors so there is something to find: in the project-like
	files a sequence whose k (< 2^31) is chosen so that a prime of the range divides one of its
	terms (found at run time up to 1e12 and 2^50; at 2^62 and the top of 2^64, where only about 1 in
	100 to 1 in 700 primes divides a term with k < 2^31 in the n range, found offline and listed in
	the table); in the small n files a window around a prime factor of a term k*b^n+c < 2^64,
	found by factoring the term (a proper factor: a prime term is not a factor of itself), and in
	test 10 (p above 2^63, where a term below 2^64 has no proper factor) around a prime found
	offline that divides k*7^n0-1 with k < 2^31.

	The reference sieve uses its own Montgomery arithmetic and a deterministic Miller-Rabin test
	(sieve of Eratosthenes below 5e7), not the program's code.  For short n ranges it steps b^n mod
	p through the range for every prime and compares it with -c/k mod p for each k; for long ones
	it runs a plain baby-step giant-step search over the whole n range per prime and k (no residue
	classes, no subsequences).

*/

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cinttypes>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <cmath>

#include "boinc_api.h"
#include "ocl.h"
#include "cl_sieve.h"
#include "log.h"

typedef unsigned __int128 u128;

namespace {

// ---------------------------------------------------------------------------------------------
// random numbers (splitmix64), fixed seeds
// ---------------------------------------------------------------------------------------------

struct Rng {
	uint64_t s;
	explicit Rng(uint64_t seed) : s(seed) {}
	uint64_t next(){
		uint64_t z = (s += 0x9E3779B97F4A7C15ull);
		z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
		z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
		return z ^ (z >> 31);
	}
	uint64_t below(uint64_t n){ return next() % n; }	// slight bias is fine here
};

// ---------------------------------------------------------------------------------------------
// Montgomery arithmetic mod an odd p < 2^64, R = 2^64
// ---------------------------------------------------------------------------------------------

struct Mont {
	uint64_t p, pinv, one, r2;
	explicit Mont(uint64_t pp) : p(pp) {
		uint64_t x = p;				// p*x == 1 mod 2^64 (Newton, 3 -> 96 bits)
		for(int i = 0; i < 5; ++i) x *= 2 - p * x;
		pinv = x;
		one = (0 - p) % p;			// 2^64 mod p
		r2 = (uint64_t)(((u128)one * one) % p);
	}
	uint64_t mul(uint64_t a, uint64_t b) const {
		const u128 t = (u128)a * b;
		const uint64_t lo = (uint64_t)t, hi = (uint64_t)(t >> 64);
		const uint64_t m = lo * pinv;
		const uint64_t mp = (uint64_t)(((u128)m * p) >> 64);
		return (hi < mp) ? hi - mp + p : hi - mp;
	}
	uint64_t to(uint64_t a) const { return mul(a % p, r2); }
	uint64_t pow(uint64_t a, uint64_t e) const {	// a in Montgomery form
		uint64_t r = one;
		while(e){
			if(e & 1) r = mul(r, a);
			a = mul(a, a);
			e >>= 1;
		}
		return r;
	}
};

static const uint32_t small_primes[] = {
	3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97 };

// deterministic for n < 2^64
bool is_prime(uint64_t n){
	if(n < 2) return false;
	if(n % 2 == 0) return n == 2;
	for(uint32_t q : small_primes){
		if(n == q) return true;
		if(n % q == 0) return false;
	}
	const Mont M(n);
	uint64_t d = n - 1;
	int s = 0;
	while(!(d & 1)){ d >>= 1; ++s; }
	const uint64_t minus_one = n - M.one;
	static const uint64_t bases[] = { 2, 325, 9375, 28178, 450775, 9780504, 1795265022 };
	for(uint64_t a : bases){
		a %= n;
		if(a == 0) continue;
		uint64_t x = M.pow(M.to(a), d);
		if(x == M.one || x == minus_one) continue;
		bool comp = true;
		for(int i = 1; i < s && comp; ++i){
			x = M.mul(x, x);
			if(x == minus_one) comp = false;
		}
		if(comp) return false;
	}
	return true;
}

uint64_t gcd64(uint64_t a, uint64_t b){ while(b){ uint64_t t = a % b; a = b; b = t; } return a; }

// Pollard-Brent, n odd composite
uint64_t rho(uint64_t n, uint64_t c){
	auto f = [&](uint64_t x){ return (uint64_t)(((u128)x * x + c) % n); };
	uint64_t y = 2, x = 2, g = 1, q = 1, ys = 2;
	const uint64_t m = 64;
	for(uint64_t r = 1; g == 1; r <<= 1){
		x = y;
		for(uint64_t i = 0; i < r; ++i) y = f(y);
		for(uint64_t k = 0; k < r && g == 1; k += m){
			ys = y;
			for(uint64_t i = 0; i < m && i < r - k; ++i){
				y = f(y);
				q = (uint64_t)(((u128)q * (x > y ? x - y : y - x)) % n);
			}
			g = gcd64(q, n);
		}
	}
	if(g == n){
		do{
			ys = f(ys);
			g = gcd64(x > ys ? x - ys : ys - x, n);
		} while(g == 1);
	}
	return g;
}

void factor(uint64_t n, std::vector<uint64_t> &out){
	if(n < 2) return;
	while(n % 2 == 0){ out.push_back(2); n /= 2; }
	for(uint64_t q = 3; q < 1000 && q * q <= n; q += 2){
		while(n % q == 0){ out.push_back(q); n /= q; }
	}
	if(n == 1) return;
	if(is_prime(n)){ out.push_back(n); return; }
	for(uint64_t c = 1; ; ++c){
		const uint64_t d = rho(n, c);
		if(d != n && d != 1){
			factor(d, out);
			factor(n / d, out);
			return;
		}
	}
}

// primes in [lo, hi]
void primes_in(uint64_t lo, uint64_t hi, std::vector<uint64_t> &out){
	if(lo < 3) lo = 3;
	if(hi <= 50000000ull){
		std::vector<char> comp(hi + 1, 0);
		for(uint64_t i = 2; i * i <= hi; ++i){
			if(comp[i]) continue;
			for(uint64_t j = i * i; j <= hi; j += i) comp[j] = 1;
		}
		for(uint64_t i = lo; i <= hi; ++i) if(!comp[i]) out.push_back(i);
		return;
	}
	for(uint64_t n = lo | 1; n <= hi; n += 2){
		if(is_prime(n)) out.push_back(n);
		if(hi - n < 2) break;		// the next n would pass hi (hi may be 2^64-1)
	}
}

// ---------------------------------------------------------------------------------------------
// test cases
// ---------------------------------------------------------------------------------------------

struct Fac {
	uint64_t p;
	int32_t k;		// signed: -k for k*b^n-1
	uint32_t n;
	bool operator<(const Fac &o) const {
		if(p != o.p) return p < o.p;
		if(k != o.k) return k < o.k;
		return n < o.n;
	}
	bool operator==(const Fac &o) const { return p == o.p && k == o.k && n == o.n; }
};

// CLASSIC: small n ranges for edge cases.  Each n is kept with probability keep/1000 (at least one
// per sequence); a planted case (window > 0) keeps every n whose term is below 2^64 and centres a
// window of that width on a prime factor of one of those terms in [pmin, pmax], smaller than the term.
// REAL: n ranges like the project's files (n = 7M to 25M, 50M to 75M).  The terms are presieved
// with the primes 3 to 997 (each n whose term has such a factor is removed, which leaves empty
// residue classes the way a sieved file has them, so the model chooses Q > 1 as it does in real
// runs), and each surviving n is kept with probability keep/10^6.  plant > 0 adds that many
// sequences whose k is chosen so that a random prime in [pmin, pmax] divides one of their terms.
enum { CLASSIC, REAL };

// Fixed entries of a case.  REAL: a planted factor P | k*b^n0+c, found offline
// for ranges where the run-time search would take too long: the sequence
// k*b^n+c is added with n0 among its n.  CLASSIC: a sequence k*b^n+c that is always in the file,
// its n kept with the case's probability like the random ones.  With P > 0 n0 is always kept, and in
// a planted case (window > 0) the window is centred on P.
struct Fixed {
	uint64_t P;
	uint32_t k;
	int c;
	uint32_t n0;
};

struct Case {
	const char *what;
	int mode;
	uint32_t base;
	int nk;			// number of sequences (CLASSIC: with the fixed ones; REAL: plus the planted and fixed ones)
	int sign;		// +1, -1, 0 = both
	uint32_t kmax;
	uint32_t nmin, nmax;
	uint32_t keep;		// CLASSIC: per 1000 n, REAL: per 10^6 presieve survivors
	uint64_t pmin, pmax;	// prime range, or for a planted CLASSIC case the range of the planted prime
	uint64_t window;	// planted CLASSIC case: width of the window around the planted prime
	int plant;		// REAL: planted sequences (found at run time)
	uint64_t seed;
	const Fixed *fixed;	// fixed sequences or planted factors (see Fixed), or NULL
	int nfixed;
};

// planted factors at p = 2^62 (test 6) and at the top of 2^64 (test 11): with k < 2^31 a prime this
// large divides one of k*b^n+c, n in a 25M range, only for about 1 in 100 to 1 in 700 primes, too slow
// to search for at run time.  Each was checked: P is prime and P | k*b^n0+c.
static const Fixed plants_2p62[] = {
	{ 4611686018427685361ull, 1675187925, +1, 63516538 },
	{ 4611686018427681517ull, 127324673, +1, 68451144 },
	{ 4611686018427680063ull, 2058425595, +1, 61793551 },
	{ 4611686018427656407ull, 1499798997, +1, 65685870 },
	{ 4611686018427626209ull, 568317197, +1, 66270692 },
	{ 4611686018427620999ull, 848397869, +1, 72387538 },
};
static const Fixed plants_top[] = {
	{ 18446744073709546337ull, 487520296, -1, 17013702 },
	{ 18446744073709538459ull, 953300128, +1, 18809629 },
	{ 18446744073709507331ull, 1855858234, +1, 21536181 },
	{ 18446744073709487057ull, 803671586, -1, 11185684 },
	{ 18446744073709429519ull, 1270497626, -1, 13520915 },
};
// test 10's planted factor: a term below 2^64 has no proper prime factor above 2^63 (its cofactor
// would be below 2), so the prime is found offline: P is prime, P | k*7^n0-1, and the term is
// far above 2^64.
static const Fixed plants_2p63_classic[] = {
	{ 13835058055321709473ull, 276366008, -1, 1338 },
};
// test 17: terms equal to a sieve modulus (P = k*2^n0+c).  The sieve moduli are the primes below 800
// and the base 2 strong probable primes above, so a modulus can be a base 2 strong pseudoprime (one
// with no prime factor below 800).  Neither kind of modulus may be reported as a factor of itself.
static const Fixed term_moduli[] = {
	{ 1194649, 149331, +1, 3 },	// 1093^2, a pseudoprime whose prime factor is below the range: no factor
	{ 2304167, 288021, -1, 3 },	// 1103 * 2089, a pseudoprime: the term is reported with 1103
	{ 65537, 1, +1, 16 },		// prime terms, kept
	{ 131071, 1, -1, 17 },
};
// sequences always in the files of tests 7 and 9: k = 1 and k = 2^31-1, the smallest and largest k
static const Fixed fixed_k1[] = { { 0, 1, +1, 0 }, { 0, 1, -1, 0 } };
static const Fixed fixed_kmin_kmax[] = { { 0, 1, +1, 0 }, { 0, 1, -1, 0 }, { 0, 2147483647u, +1, 0 }, { 0, 2147483647u, -1, 0 } };
#define FIXED(a) a, (int)(sizeof(a)/sizeof(a[0]))

static const Case cases[] = {
	// project-like files: about 0.5% to 1% of the n range remaining
	{ "base 2, 20 k +1, n 50M-75M, p 1e9 with a 2-PRP (PSP-like)", REAL,  2, 20, +1, 1000000, 50000000, 75000000, 37000,
	  1005600000ull, 1006100000ull, 0, 0, 0x5EED1001ull },
	{ "base 5, 78 k, n 7M-25M, planted p 1e12 (SR5-like)", REAL, 5, 70, 0, 2000000, 7000000, 25000000, 37000,
	  1000000000000ull, 1000000200000ull, 0, 8, 0x5EED1002ull },
	{ "base 3, 30 k -1, n 10M-20M, p 1e7",        REAL,  3, 30, -1, 1000000, 10000000, 20000000, 60000,
	  10000000ull, 10300000ull, 0, 0, 0x5EED1003ull },
	{ "base 2, 12 k, n 7M-25M, planted p 2^50",   REAL,  2,  4,  0, 1000000, 7000000, 25000000, 30000,
	  (1ull << 50), (1ull << 50) + 300000, 0, 8, 0x5EED1004ull },
	{ "base 6, 15 k, n 20M-30M, p 1e6",           REAL,  6, 15,  0, 1000000, 20000000, 30000000, 60000,
	  1000000ull, 1200000ull, 0, 0, 0x5EED1005ull },
	{ "base 2, 20 k +1, n 50M-75M, planted p 2^62", REAL, 2, 14, +1, 1000000, 50000000, 75000000, 37000,
	  (1ull << 62), (1ull << 62) + 300000, 0, 0, 0x5EED1006ull, FIXED(plants_2p62) },
	// edge cases: small n, p from 3, n up to 2^31-1, p above 2^63 and at the top of the range
	{ "base 2, k = 1 and 1 k, dense n, p from 3", CLASSIC,  2,   3, +1, 1000000,          1,       3000, 1000, 3, 100000, 0, 0, 0x5EED0000ull, FIXED(fixed_k1) },
	{ "base 5, 100 k, p from 3",                  CLASSIC,  5, 100,  0, 1000000,          1,       1500,  200, 3, 50000, 0, 0, 0x5EED0003ull },
	{ "base 10, k = 1 and 2^31-1, n to 2^31-1",   CLASSIC, 10,   6,  0, 1000000, 2147479648u, 2147483647u, 500, 1000, 200000, 0, 0, 0x5EED0004ull, FIXED(fixed_kmin_kmax) },
	{ "base 7, 60 k, planted p above 2^63",       CLASSIC,  7,  60,  0, 100000,           1,       2000,  300, 1ull << 63, UINT64_MAX, 300000, 0, 0x5EED0009ull, FIXED(plants_2p63_classic) },
	{ "base 3, 20 k, n 7M-25M, planted p at the top of 2^64", REAL, 3, 15, 0, 1000000, 7000000, 25000000, 30000,
	  UINT64_MAX - 300000, UINT64_MAX, 0, 0, 0x5EED100Bull, FIXED(plants_top) },
	// large bases: b = 2^31-1 (prime, the largest b) with p above b, b = 2^31-2 (seven prime factors) from p = 3
	{ "base 2^31-1, 20 k, n 7M-25M, planted p 1e10", REAL, 2147483647u, 14, 0, 1000000, 7000000, 25000000, 30000,
	  10000000000ull, 10000300000ull, 0, 6, 0x5EED100Cull },
	{ "base 2^31-2, 30 k, p from 3",              CLASSIC, 2147483646u, 30, 0, 1000000,   1,       1500,  300, 3, 50000, 0, 0, 0x5EED000Dull },
	// many sequences: 150 and 500 with project-like n, and 512 (MAX_SEQUENCES) from p = 3 with k up to
	// 10^7, so most k are past the quadratic character table budget and use the Jacobi symbol
	{ "base 2, 150 k +1, n 50M-55M, p 1e7",       REAL,  2, 150, +1, 1000000, 50000000, 55000000, 37000,
	  10000000ull, 10200000ull, 0, 0, 0x5EED100Eull },
	{ "base 3, 500 k, n 1M-3M, planted p 1e9",    REAL,  3, 492,  0, 1000000, 1000000, 3000000, 30000,
	  1000000000ull, 1000300000ull, 0, 8, 0x5EED100Full },
	{ "base 5, 512 k (most sequences), p from 3",  CLASSIC, 5,  512, 0, 10000000,         1,       1500,  200, 3, 50000, 0, 0, 0x5EED0010ull },
	// terms equal to a prime or a base 2 pseudoprime of the range (term_moduli)
	{ "base 2, prime and pseudoprime terms",       CLASSIC, 2,    8, 0, 1000000,          1,       2000,  300, 1100, 2310000, 0, 0, 0x5EED0011ull, FIXED(term_moduli) },
};
static_assert(MAX_SEQUENCES >= 512, "self test 16 has 512 sequences");
#define NUM_CASES (sizeof(cases)/sizeof(cases[0]))

// Known checksums of each file: run A (and B and E) with the Q the model chooses (q_a), run C (Q = 60
// when q_a is 1, else Q = 1) and run D (Q = 720).  Made with CPU tools that are not part of this
// source: a CPU emulator that runs the kernels as C++ on the program's prime list (the primes below
// 800, then the base 2 strong probable primes), and the kernels compiled for x86-64 and run on a CPU
// OpenCL stand-in (tests 14 to 16, and the same values as the emulator for the others); test 8 also
// from an RTX GPU run of the self test, with the same values.  Test 7's values are the earlier ones
// without its prime terms, which were once reported as factors.  Test 10's values (its planted
// sequence) and test 17's are from a CPU OpenCL stand-in run that reproduced the known values of
// tests 7 to 9, 13 and the earlier test 10 file.  They change whenever the test files (cases[],
// make_case, the seeds), the BSGS plan, the Q model or the checksum definition change: then
// regenerate them from a trusted run (a failing run prints the values it got).
struct Expected {
	uint32_t q_a;
	uint64_t ck_a, ck_c, ck_d;
};

static const Expected expected[] = {
	{ 60, 0x390F0AF8AC58CE2Dull, 0x39B40269CAFD4053ull, 0x39017563EFBEEE06ull },
	{ 12, 0x388D4C1892B48A9Dull, 0x9561CD3B8ED7BCB9ull, 0xEEA9A23AD1E28AB8ull },
	{ 12, 0xC3DA3130AC596889ull, 0xC3DAC340C20BF9F1ull, 0xC3DA096BBB0CD85Aull },
	{ 36, 0xFE1A901B9ED23A05ull, 0x14C857474790806Cull, 0xD0F83335034A24A2ull },
	{ 12, 0x5B18F63B2AD34B17ull, 0x5B18FD25F1F640BAull, 0x5B18F39CCBDACD2Cull },
	{ 36, 0x26B72189F2EE6FDFull, 0xB0E7E267A56A998Cull, 0xFB4909D4D6DBE458ull },
	{ 1, 0x0D504C85C34A794Aull, 0x0D504C8232C9CDC4ull, 0x0D504C8C62485F69ull },
	{ 1, 0xCB7B8730F06D3661ull, 0xCB7B873A011DBB7Full, 0xCB7B874C02709C1Eull },
	{ 1, 0x71EC38BA1642F7CAull, 0x71EC38B08A5749ECull, 0x71EC38FA5347003Aull },
	{ 1, 0x68E5DAF68C919BBDull, 0x335E4CA220FA1054ull, 0xAF6602639A2E8FBBull },
	{ 12, 0xD49828D6A1F5AF63ull, 0x1F91EE2B86425702ull, 0xAF8FBEF5BCC25AF8ull },
	{ 24, 0x2667D2FE1A1B3709ull, 0x292CCB1E3542BF8Eull, 0x26165C32231B5FEEull },
	{ 1, 0x8C70F3594D1F303Full, 0x8C70F35B43399848ull, 0x8C70F36442067BD2ull },
	{ 12, 0x95BA307067574D93ull, 0x95BB2998C92F9C39ull, 0x95BA4823745092A1ull },
	{ 4, 0x70D94A24FFAFE03Cull, 0x7123F751C1D977EFull, 0x71C049DB4ED46DD2ull },
	{ 1, 0x36AD435752E39665ull, 0x36AD438A9F324648ull, 0x36AD43E69406A7EAull },
	{ 1, 0x5A25211AB7434280ull, 0x5A251EE5A20F39ACull, 0x5A253392D7FEE005ull },
};
static_assert(sizeof(expected)/sizeof(expected[0]) == NUM_CASES, "one expected[] entry per test case");

struct Seq {
	uint32_t k;
	int c;
	std::vector<uint32_t> n;	// remaining n, ascending
};

// k*b^n+c, or 0 if it is 2^64 or more (k*b^n may be 2^64: 1*2^64-1 = 2^64-1)
uint64_t small_term(uint32_t k, uint32_t b, uint32_t n, int c){
	u128 v = k;
	for(uint32_t i = 0; i < n; ++i){
		v *= b;				// v <= 2^64 and b < 2^31: no overflow
		if(v > (u128)UINT64_MAX + 1) return 0;
	}
	v += c;
	return (v >> 64) ? 0 : (uint64_t)v;
}

// Builds the sequences of a case and, for a planted case, the prime window.
void make_case_classic(const Case &cs, std::vector<Seq> &seqs, uint64_t &pmin, uint64_t &pmax){
	Rng rng(cs.seed);
	seqs.clear();
	auto add = [&](uint32_t k, int c, uint32_t n0){
		Seq s;
		s.k = k;
		s.c = c;
		for(uint32_t n = cs.nmin; ; ++n){
			// planted cases keep every n whose term fits 64 bits, so the planted factor is there,
			// and a planted fixed sequence keeps its n0
			const bool small = cs.window && small_term(k, cs.base, n, c) != 0;
			if(small || (n0 && n == n0) || rng.below(1000) < cs.keep) s.n.push_back(n);
			if(n == cs.nmax) break;
		}
		if(s.n.empty()) s.n.push_back(cs.nmin + (uint32_t)rng.below(cs.nmax - cs.nmin + 1));
		seqs.push_back(s);
	};
	for(int i = 0; i < cs.nfixed; ++i) add(cs.fixed[i].k, cs.fixed[i].c, cs.fixed[i].P ? cs.fixed[i].n0 : 0);	// fixed sequences first
	while((int)seqs.size() < cs.nk){
		uint32_t k = 2 + (uint32_t)rng.below(cs.kmax - 1);
		if(cs.base % 2 == 1) k &= ~1u;			// odd b: odd k gives only even terms
		if(k < 2 || k % cs.base == 0) continue;
		const int c = cs.sign ? cs.sign : ((rng.next() & 1) ? 1 : -1);
		bool dup = false;
		for(const Seq &s : seqs) if(s.k == k && s.c == c) dup = true;
		if(dup) continue;
		add(k, c, 0);
	}

	pmin = cs.pmin;
	pmax = cs.pmax;
	if(!cs.window) return;

	// planted prime: the P of a planted fixed sequence, else a prime factor in [pmin, pmax] of a term
	// k*b^n+c < 2^64, below the term (a prime term equal to p is not a factor: the program keeps it)
	std::vector<uint64_t> cand;
	for(const Seq &s : seqs){
		for(uint32_t n : s.n){
			const uint64_t t = small_term(s.k, cs.base, n, s.c);
			if(!t) break;
			std::vector<uint64_t> f;
			factor(t, f);
			for(uint64_t q : f) if(q >= cs.pmin && q <= cs.pmax && q != t) cand.push_back(q);	// not a prime term itself
		}
	}
	uint64_t centre = cs.pmin + (cs.pmax - cs.pmin) / 2;
	const Fixed *planted = NULL;
	for(int i = 0; i < cs.nfixed; ++i) if(cs.fixed[i].P) planted = &cs.fixed[i];
	if(planted) centre = planted->P;
	else if(!cand.empty()){
		std::sort(cand.begin(), cand.end());
		centre = cand[rng.below(cand.size())];
	}
	const uint64_t half = cs.window / 2;
	pmin = (centre - cs.pmin > half) ? centre - half : cs.pmin;
	pmax = (cs.pmax - centre > half) ? centre + half : cs.pmax;
}

bool k_ok(uint64_t k, uint32_t base, uint64_t kmax){
	return k >= 2 && k <= kmax && k % base != 0 && !(base % 2 == 1 && k % 2 == 1);
}

// remaining n of k*b^n+c, n in [nmin, nmax]: presieved with 3..997, then each survivor kept with
// probability keep/10^6.  alive is a work buffer of nmax-nmin+1 bytes.
void real_ns(const Case &cs, uint32_t k, int c, Rng &rng, std::vector<char> &alive, std::vector<uint32_t> &out){
	const uint32_t span = cs.nmax - cs.nmin + 1;
	alive.assign(span, 1);
	for(uint32_t q = 3; q < 1000; q += 2){
		bool prime = true;
		for(uint32_t d = 3; d * d <= q; d += 2) if(q % d == 0) prime = false;
		if(!prime || cs.base % q == 0 || k % q == 0) continue;
		// order of b mod q, and the x in one period with q | k*b^(nmin+x)+c
		uint32_t ord = 0;
		{ uint64_t v = cs.base % q; for(uint32_t e = 1; ; ++e){ if(v == 1){ ord = e; break; } v = v * cs.base % q; } }
		uint64_t bn = 1;
		{ uint64_t x = cs.base % q; for(uint32_t e = cs.nmin; e; e >>= 1){ if(e & 1) bn = bn * x % q; x = x * x % q; } }
		uint64_t v = (uint64_t)(k % q) * bn % q;		// k*b^(nmin+x) mod q
		const uint64_t want = (c > 0) ? q - 1 : 1;	// == -c mod q
		for(uint32_t x = 0; x < ord; ++x){
			if(v == want) for(uint32_t y = x; y < span; y += ord) alive[y] = 0;
			v = v * cs.base % q;
		}
	}
	out.clear();
	for(uint32_t x = 0; x < span; ++x){
		if(alive[x] && rng.below(1000000) < cs.keep) out.push_back(cs.nmin + x);
	}
	if(out.empty()) out.push_back(cs.nmin + (uint32_t)rng.below(span));
}

void make_case_real(const Case &cs, std::vector<Seq> &seqs, uint64_t &pmin, uint64_t &pmax){
	Rng rng(cs.seed);
	seqs.clear();
	pmin = cs.pmin;
	pmax = cs.pmax;
	std::vector<char> alive;
	auto dup = [&](uint32_t k, int c){ for(const Seq &s : seqs) if(s.k == k && s.c == c) return true; return false; };
	while((int)seqs.size() < cs.nk){
		const uint32_t k = 2 + (uint32_t)rng.below(cs.kmax - 1);
		const int c = cs.sign ? cs.sign : ((rng.next() & 1) ? 1 : -1);
		if(!k_ok(k, cs.base, cs.kmax) || dup(k, c)) continue;
		Seq s;
		s.k = k;
		s.c = c;
		real_ns(cs, k, c, rng, alive, s.n);
		seqs.push_back(s);
	}
	// planted: a random prime P in [pmin, pmax] and an n0 in range, then the k < 2^31 with
	// P | k*b^n0+c, i.e. k == -c/b^n0 mod P: step n0 until such a k is small enough
	const uint32_t span = cs.nmax - cs.nmin + 1;
	for(int pl = 0; pl < cs.plant; ++pl){
		uint64_t P;
		do{ P = (cs.pmin + rng.below(cs.pmax - cs.pmin + 1)) | 1; } while(P > cs.pmax || !is_prime(P));
		const int c = cs.sign ? cs.sign : ((rng.next() & 1) ? 1 : -1);
		const Mont M(P);
		const uint64_t bm = M.to(cs.base), binv = M.pow(bm, P - 2);
		uint32_t x = (uint32_t)rng.below(span);
		uint64_t v = M.pow(binv, (uint64_t)cs.nmin + x);		// b^-n0
		v = (c > 0) ? (v ? P - v : 0) : v;				// -c/b^n0
		uint32_t k = 0;
		for(uint64_t tries = 0; ; ++tries){
			const uint64_t kk = M.mul(v, 1);			// out of Montgomery form
			if(k_ok(kk, cs.base, 0x7FFFFFFFull) && !dup((uint32_t)kk, c)){ k = (uint32_t)kk; break; }
			v = M.mul(v, binv);
			if(++x == span){ x = 0; v = M.pow(binv, cs.nmin); v = (c > 0) ? (v ? P - v : 0) : v; }
		}
		Seq s;
		s.k = k;
		s.c = c;
		real_ns(cs, k, c, rng, alive, s.n);
		const uint32_t n0 = cs.nmin + x;
		if(!std::binary_search(s.n.begin(), s.n.end(), n0)){
			s.n.insert(std::upper_bound(s.n.begin(), s.n.end(), n0), n0);
		}
		seqs.push_back(s);
	}
	// planted factors found offline (Fixed): the sequence with n0 among its n
	for(int i = 0; i < cs.nfixed; ++i){
		const Fixed &fx = cs.fixed[i];
		if(dup(fx.k, fx.c)) continue;
		Seq s;
		s.k = fx.k;
		s.c = fx.c;
		real_ns(cs, fx.k, fx.c, rng, alive, s.n);
		if(!std::binary_search(s.n.begin(), s.n.end(), fx.n0)){
			s.n.insert(std::upper_bound(s.n.begin(), s.n.end(), fx.n0), fx.n0);
		}
		seqs.push_back(s);
	}
}

void make_case(const Case &cs, std::vector<Seq> &seqs, uint64_t &pmin, uint64_t &pmax){
	if(cs.mode == CLASSIC) make_case_classic(cs, seqs, pmin, pmax);
	else make_case_real(cs, seqs, pmin, pmax);
}

bool write_input(const char *name, uint32_t base, const std::vector<Seq> &seqs){
	FILE *f = my_fopen(name, "w");
	if(!f) return false;
	for(const Seq &s : seqs){
		fprintf(f, "ABCD %u*%u^$a%+d [%u]\n", s.k, base, s.c, s.n[0]);
		for(size_t i = 1; i < s.n.size(); ++i) fprintf(f, "%u\n", s.n[i] - s.n[i-1]);
	}
	return fclose(f) == 0;
}

// CPU reference, short n ranges: each remaining term's smallest prime factor in [pmin, pmax], by
// stepping b^n through the range for every prime
void reference_linear(uint32_t base, const std::vector<Seq> &seqs, uint32_t nmin, uint32_t nmax,
	       uint64_t pmin, uint64_t pmax, std::vector<Fac> &out){
	const uint32_t span = nmax - nmin + 1;
	std::vector<std::vector<char>> live(seqs.size(), std::vector<char>(span, 0));
	for(size_t i = 0; i < seqs.size(); ++i) for(uint32_t n : seqs[i].n) live[i][n - nmin] = 1;

	std::vector<uint64_t> primes;
	primes_in(pmin, pmax, primes);

	std::vector<std::pair<uint64_t, int>> tg;
	for(uint64_t p : primes){
		if(base % p == 0) continue;
		const Mont M(p);
		tg.clear();
		for(size_t i = 0; i < seqs.size(); ++i){
			if(seqs[i].k % p == 0) continue;
			const uint64_t kinv = M.pow(M.to(seqs[i].k), p - 2);	// Montgomery form of 1/k
			// k*b^n == -c  <=>  b^n == -c/k
			const uint64_t t = (seqs[i].c > 0) ? (kinv ? p - kinv : 0) : kinv;
			tg.push_back(std::make_pair(t, (int)i));
		}
		if(tg.empty()) continue;
		std::sort(tg.begin(), tg.end());
		const uint64_t bm = M.to(base);
		uint64_t v = M.pow(bm, nmin);
		for(uint32_t j = 0; j < span; ++j, v = M.mul(v, bm)){
			auto it = std::lower_bound(tg.begin(), tg.end(), std::make_pair(v, -1));
			for(; it != tg.end() && it->first == v; ++it){
				const int i = it->second;
				if(!live[i][j]) continue;
				if(small_term(seqs[i].k, base, nmin + j, seqs[i].c) == p) continue;	// the term is p: prime, not a factor
				live[i][j] = 0;
				Fac f;
				f.p = p;
				f.k = seqs[i].c > 0 ? (int32_t)seqs[i].k : -(int32_t)seqs[i].k;
				f.n = nmin + j;
				out.push_back(f);
			}
		}
	}
	std::sort(out.begin(), out.end());
}

// CPU reference, long n ranges: for every prime a baby-step giant-step search over the whole n
// range (one baby table per prime, shared by the k).  b^x == y, x in [0, span): baby steps b^j,
// j < m, giant steps y*b^(-m*i); x = m*i + j.  If b has order below m (found while taking the baby
// steps) the table holds the whole group: x = dlog(y) + t*order.  Every solution in the range is
// found, the smallest prime per remaining term is kept.
void reference_bsgs(uint32_t base, const std::vector<Seq> &seqs, uint32_t nmin, uint32_t nmax,
		    uint64_t pmin, uint64_t pmax, std::vector<Fac> &out){
	const uint64_t span = (uint64_t)nmax - nmin + 1;
	uint64_t m = (uint64_t)sqrt((double)span * (double)seqs.size());
	if(m < 16) m = 16;
	if(m > span) m = span;
	uint32_t cap = 1;
	while(cap < 2 * m) cap <<= 1;
	std::vector<uint64_t> key(cap);
	std::vector<uint32_t> val(cap), gen(cap, 0);
	uint32_t g = 0;
	auto slot = [&](uint64_t v){ return (uint32_t)((v * 0x9E3779B97F4A7C15ull) >> 40) & (cap - 1); };

	std::vector<uint64_t> primes;
	primes_in(pmin, pmax, primes);
	std::vector<Fac> cand;
	for(uint64_t p : primes){
		if(base % p == 0) continue;
		const Mont M(p);
		const uint64_t bm = M.to(base), binv = M.pow(bm, p - 2);
		++g;
		uint64_t v = M.one, ord = 0;
		for(uint64_t j = 0; j < m; ++j){
			if(j && v == M.one){ ord = j; break; }
			uint32_t h = slot(v);
			while(gen[h] == g && key[h] != v) h = (h + 1) & (cap - 1);
			if(gen[h] != g){ gen[h] = g; key[h] = v; val[h] = (uint32_t)j; }
			v = M.mul(v, bm);
		}
		auto find = [&](uint64_t y, uint64_t &j) -> bool {
			uint32_t h = slot(y);
			while(gen[h] == g){ if(key[h] == y){ j = val[h]; return true; } h = (h + 1) & (cap - 1); }
			return false;
		};
		const uint64_t bnmin_inv = M.pow(binv, nmin), gm = M.pow(binv, m);
		for(size_t i = 0; i < seqs.size(); ++i){
			if(seqs[i].k % p == 0) continue;
			const uint64_t kinv = M.pow(M.to(seqs[i].k), p - 2);
			const uint64_t t = (seqs[i].c > 0) ? (kinv ? p - kinv : 0) : kinv;	// -c/k
			const uint64_t y = M.mul(t, bnmin_inv);					// b^x == y
			auto hit = [&](uint64_t x){
				const uint32_t n = nmin + (uint32_t)x;
				if(!std::binary_search(seqs[i].n.begin(), seqs[i].n.end(), n)) return;
				if(small_term(seqs[i].k, base, n, seqs[i].c) == p) return;	// the term is p: prime, not a factor
				Fac f;
				f.p = p;
				f.k = seqs[i].c > 0 ? (int32_t)seqs[i].k : -(int32_t)seqs[i].k;
				f.n = n;
				cand.push_back(f);
			};
			uint64_t j;
			if(ord){
				if(find(y, j)) for(uint64_t x = j; x < span; x += ord) hit(x);
			}
			else{
				uint64_t gv = y;
				for(uint64_t base_x = 0; base_x < span; base_x += m, gv = M.mul(gv, gm)){
					if(find(gv, j) && base_x + j < span) hit(base_x + j);
				}
			}
		}
	}
	// smallest prime per term
	std::sort(cand.begin(), cand.end(), [](const Fac &a, const Fac &b){
		if(a.k != b.k) return a.k < b.k;
		if(a.n != b.n) return a.n < b.n;
		return a.p < b.p; });
	for(size_t i = 0; i < cand.size(); ++i){
		if(i && cand[i].k == cand[i-1].k && cand[i].n == cand[i-1].n) continue;
		out.push_back(cand[i]);
	}
	std::sort(out.begin(), out.end());
}

void reference(uint32_t base, const std::vector<Seq> &seqs, uint32_t nmin, uint32_t nmax,
	       uint64_t pmin, uint64_t pmax, std::vector<Fac> &out){
	if(nmax - nmin < 100000) reference_linear(base, seqs, nmin, nmax, pmin, pmax, out);
	else reference_bsgs(base, seqs, nmin, nmax, pmin, pmax, out);
}

// The factors of a factor file, its last line (without the newline) and the number of bad lines.
// Every line must be a factor line exactly as the program writes it ("p | k*b^n+1" of this base),
// "no factors", or the checksum line (16 hex digits) as the last line.  Any other line, and a last
// line without its newline (partly written), counts as bad.
bool read_factors(const char *name, uint32_t base, std::vector<Fac> &out, std::string *last = NULL, int *bad = NULL){
	FILE *f = my_fopen(name, "r");
	if(!f) return false;
	char line[512];
	int nbad = 0;
	bool after_checksum = false;		// a line follows the checksum line
	while(fgets(line, sizeof(line), f)){
		std::string body(line);
		const bool newline = !body.empty() && body.back() == '\n';
		body.erase(body.find_last_not_of("\r\n") + 1);
		if(last) *last = body;
		if(after_checksum) ++nbad;
		after_checksum = false;
		if(!newline){ ++nbad; continue; }
		uint64_t p;
		uint32_t k, b, n, one;
		char bar, sign;
		if(sscanf(line, "%" SCNu64 " %c %" SCNu32 "*%" SCNu32 "^%" SCNu32 "%c%" SCNu32,
			  &p, &bar, &k, &b, &n, &sign, &one) == 7 && bar == '|' && one == 1 && b == base && (sign == '+' || sign == '-')){
			char again[128];
			snprintf(again, sizeof(again), "%" PRIu64 " | %u*%u^%u%c1", p, k, b, n, sign);
			if(body == again){
				Fac x;
				x.p = p;
				x.k = (sign == '+') ? (int32_t)k : -(int32_t)k;
				x.n = n;
				out.push_back(x);
				continue;
			}
		}
		if(body == "no factors") continue;
		if(body.size() == 16 && body.find_first_not_of("0123456789ABCDEF") == std::string::npos){ after_checksum = true; continue; }
		++nbad;
	}
	fclose(f);
	std::sort(out.begin(), out.end());
	if(bad) *bad = nbad;
	return true;
}

const char *TEST_INPUT = "rssieve_selftest_input.txt";
const char *TEST_FACTORS = "rssieve_selftest_factors.txt";

struct RunResult {
	std::vector<Fac> factors;
	uint64_t checksum;
	uint32_t q;
	uint32_t ls;
	double sec;
	uint64_t resumed_p;	// run E: p of the checkpoint the run resumed from (0: started from the beginning)
	uint32_t numresults;	// factor array size
	uint64_t reads, overflows;	// reads of the results, and those after a factor array overflow
	uint32_t min_seg_primes;	// fewest primes per segment
	workStatus st;		// the sieve's state at the end of the run
	std::string last_line;	// last line of the factor file
	int bad_lines;		// lines of the factor file that are not factor, "no factors" or checksum lines
};

// One sieve of the test file, from the beginning, or with resume (run E) from the checkpoint file
// in the working directory, with the checksum line written at the end.
void run_gpu(oclDevice hardware, const searchData &base_sd, uint64_t pmin, uint64_t pmax,
	     uint32_t q, uint32_t ls, uint32_t seg_primes, RunResult &r, bool resume = false, uint32_t numresults = 1000000){
	searchData sd = base_sd;
	sd.test = true;
	sd.input_file = TEST_INPUT;
	sd.factor_file = TEST_FACTORS;
	sd.forced_q = q;
	sd.ls = ls;
	sd.seg_primes = seg_primes;
	sd.write_checksum = resume;
	sd.test_resume = resume;
	sd.test_resumed_p = 0;
	sd.write_state_a_next = true;
	sd.verbose = false;
	sd.bitmap = NULL;
	sd.numresults = numresults;		// factor array size (the test does not multiply it at small p)
	workStatus st = {};
	st.pmin = pmin;
	st.pmax = pmax;
	const auto t0 = std::chrono::steady_clock::now();
	g_quiet = true;			// the sieve's own report is not shown, the self test prints its own
	cl_sieve(hardware, st, sd);
	g_quiet = false;
	r.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
	r.checksum = st.checksum;
	r.q = sd.subseq_q;
	r.ls = sd.ls;
	r.resumed_p = sd.test_resumed_p;
	r.numresults = sd.numresults;
	r.reads = sd.result_reads;
	r.overflows = sd.overflow_reads;
	r.min_seg_primes = sd.min_seg_primes;
	r.st = st;
	r.factors.clear();
	r.last_line.clear();
	r.bad_lines = 0;
	if(!read_factors(TEST_FACTORS, st.base, r.factors, &r.last_line, &r.bad_lines)){
		fprintf(stderr, "Error: self test: cannot read %s\n", TEST_FACTORS);
		printf("Error: self test: cannot read %s\n", TEST_FACTORS);
		exit(EXIT_FAILURE);
	}
}

// both lines of a report: to stdout, and to stderr without the checksum (the checksum goes to
// stdout only)
void both(const char *out, const char *err){
	printf("%s", out);
	fprintf(stderr, "%s", err);
}

// the first differences between two sorted factor lists
void report_diff(const std::vector<Fac> &want, const std::vector<Fac> &got, uint32_t base){
	size_t i = 0, j = 0;
	int shown = 0;
	char line[256];
	while((i < want.size() || j < got.size()) && shown < 5){
		const bool missing = (j == got.size() || (i < want.size() && want[i] < got[j]));
		const bool extra = !missing && (i == want.size() || got[j] < want[i]);
		if(!missing && !extra){ ++i; ++j; continue; }
		const Fac &f = missing ? want[i++] : got[j++];
		snprintf(line, sizeof(line), "                %s %" PRIu64 " | %d*%u^%u%+d\n", missing ? "missing" : "extra  ",
			 f.p, f.k < 0 ? -f.k : f.k, base, f.n, f.k < 0 ? -1 : 1);
		both(line, line);
		++shown;
	}
}

} // namespace

void run_test( oclDevice hardware, workStatus & st, searchData & sd ){

	(void)st;
	const auto t0 = std::chrono::steady_clock::now();
	char out[512], err[512];

	msg("\nSelf test\n");
	msg("  %u input files, each sieved 5 or 6 ways and compared with a CPU reference sieve\n", (unsigned)NUM_CASES);
	msg("  and the known checksums:\n");
	msg("    A  Q chosen by the model, the largest BSGS local size, the normal segment size\n");
	msg("    B  the same Q, local size 64, 3001 primes per segment\n");
	msg("    C  Q=1 (Q=60 when the model chooses 1)\n");
	msg("    D  Q=720\n");
	msg("    E  checkpoint resume: sieve the first half of the range and save a checkpoint there,\n");
	msg("       damage the end of the factor file, then sieve the whole range: it must resume from\n");
	msg("       the checkpoint, repair the factor file and give the same result as A\n");
	msg("    F  as A with a factor array of an eighth of the factors, so the results are read\n");
	msg("       many times and the array overflows: the sieve must go back to the segment that\n");
	msg("       overflowed and give the same result as A (only for files with enough factors)\n");

	int failed = 0;
	char summary[NUM_CASES][160];

	for(size_t ci = 0; ci < NUM_CASES; ++ci){
		const Case &cs = cases[ci];
		std::vector<Seq> seqs;
		uint64_t pmin, pmax;
		make_case(cs, seqs, pmin, pmax);
		size_t terms = 0;
		for(const Seq &s : seqs) terms += s.n.size();
		if(!write_input(TEST_INPUT, cs.base, seqs)){
			fprintf(stderr, "Error: self test: cannot write %s\n", TEST_INPUT);
			printf("Error: self test: cannot write %s\n", TEST_INPUT);
			exit(EXIT_FAILURE);
		}

		msg("\nTest %u of %u: %s\n", (unsigned)(ci + 1), (unsigned)NUM_CASES, cs.what);
		msg("  File        %zu sequences, base %u, %zu terms, n %u to %u\n", seqs.size(), cs.base, terms, cs.nmin, cs.nmax);
		msg("  p range     %" PRIu64 " to %" PRIu64 "\n", pmin, pmax);

		const auto tr = std::chrono::steady_clock::now();
		std::vector<Fac> want;
		reference(cs.base, seqs, cs.nmin, cs.nmax, pmin, pmax, want);
		msg("  Reference   %zu factors (%.1f s)\n", want.size(),
		    std::chrono::duration<double>(std::chrono::steady_clock::now() - tr).count());

		RunResult ra, rb, rc, rd;
		run_gpu(hardware, sd, pmin, pmax, 0, 0, 0, ra);

		// The known checksums are for the Q the model chose when they were made.  Another Q means
		// the Q model (or the file) differs from the one the table was made with, and the checksums
		// cannot be verified: stop with an error.
		if(ra.q != expected[ci].q_a){
			printf("Error: self test %u: the model chose Q=%u instead of Q=%u, the checksums cannot be verified\n",
			       (unsigned)(ci + 1), ra.q, expected[ci].q_a);
			fprintf(stderr, "Error: self test %u: the model chose Q=%u instead of Q=%u, the checksums cannot be verified\n",
				(unsigned)(ci + 1), ra.q, expected[ci].q_a);
			remove(TEST_INPUT);
			remove(TEST_FACTORS);
			boinc_finish(EXIT_FAILURE);
		}
		run_gpu(hardware, sd, pmin, pmax, 0, 64, 3001, rb);
		run_gpu(hardware, sd, pmin, pmax, (ra.q == 1) ? 60 : 1, 0, 0, rc);
		run_gpu(hardware, sd, pmin, pmax, 720, 0, 0, rd);

		// E: resume.  A run of [pmin, mid] with 1000 primes per segment, then its final state is
		// written (with the program's write_state) as the checkpoint a run of [pmin, pmax] would
		// leave at p = mid+1: the checksum, prime and factor counts at a point do not depend on the
		// segments.  A factor line of a later prime and a partly written line are appended to the
		// factor file, as if the program had stopped while writing them.  The second run, of
		// [pmin, pmax], resumes from the checkpoint at start-up and runs the rest in the normal
		// loop: it must check the factor file, remove both lines, find the rest of the factors, and
		// end with A's factors and checksum and the checksum line.  mid is just below the middle
		// reference factor, so there are factors on both sides.
		uint64_t mid = (want.size() >= 2) ? want[want.size() / 2].p - 1 : pmin + (pmax - pmin) / 2;
		if(mid < pmin) mid = pmin;
		RunResult re1, re;
		std::vector<Fac> want1;			// the reference factors up to mid
		for(const Fac &x : want) if(x.p <= mid) want1.push_back(x);
		remove(TEST_STATE_FILENAME_A);
		remove(TEST_STATE_FILENAME_B);
		run_gpu(hardware, sd, pmin, mid, 0, 0, 1000, re1);
		const bool e1_ok = (re1.factors == want1) && re1.bad_lines == 0 && re1.q == ra.q;
		workStatus ck = re1.st;
		ck.pmax = ra.st.pmax;			// the whole range, as the program stores it
		ck.kcount = (int32_t)seqs.size();	// cleared when the run frees its sequences (klist is kept)
		{
			searchData wsd = sd;
			wsd.test = true;			// the self test's checkpoint file names
			wsd.write_state_a_next = true;
			if(!write_state(ck, wsd)){
				fprintf(stderr, "Error: self test: cannot write %s\n", TEST_STATE_FILENAME_A);
				printf("Error: self test: cannot write %s\n", TEST_STATE_FILENAME_A);
				exit(EXIT_FAILURE);
			}
		}
		{
			FILE *f = my_fopen(TEST_FACTORS, "a");
			if(!f){
				fprintf(stderr, "Error: self test: cannot write %s\n", TEST_FACTORS);
				printf("Error: self test: cannot write %s\n", TEST_FACTORS);
				exit(EXIT_FAILURE);
			}
			const Fac *later = NULL;		// the smallest reference factor above the checkpoint
			for(const Fac &x : want) if(x.p > mid && (!later || x.p < later->p)) later = &x;
			if(later) fprintf(f, "%" PRIu64 " | %d*%u^%u%+d\n", later->p, later->k < 0 ? -later->k : later->k, cs.base, later->n, later->k < 0 ? -1 : 1);
			fprintf(f, "%" PRIu64 " | 1", (mid + 1) | 1);	// partly written line, no newline
			fclose(f);
		}
		run_gpu(hardware, sd, pmin, pmax, 0, 0, 1000, re, true);
		const bool resumed = e1_ok && (re.resumed_p == ck.p);	// it continued from the checkpoint, not from pmin
		remove(TEST_STATE_FILENAME_A);
		remove(TEST_STATE_FILENAME_B);
		char ck_line[32];
		snprintf(ck_line, sizeof(ck_line), "%016" PRIX64, re.checksum);
		const bool line_ok = (re.last_line == ck_line);

		// F: a factor array of an eighth of the reference factors (at least 64), so the results are
		// read many times and the array overflows.  The array must hold the factors of the smallest
		// segment (a p range of 60, or less than 64 after the start is moved to a number coprime to
		// 30), or the run stops with an error: it holds at least twice the reference factors of any
		// p range of 64 (a remaining term with two factors there is reported twice), plus 16.  Files
		// whose factors do not need more than one array have no run F.
		uint32_t f_size = 64;
		{
			std::vector<uint64_t> ps;
			for(const Fac &x : want) ps.push_back(x.p);
			std::sort(ps.begin(), ps.end());
			size_t dense = 0;		// most reference factors in a p range of 64
			for(size_t i = 0, j = 0; i < ps.size(); ++i){
				while(j < ps.size() && ps[j] < ps[i] + 64) ++j;
				dense = std::max(dense, j - i);
			}
			f_size = (uint32_t)std::max<size_t>({ (size_t)64, want.size() / 8, 2 * dense + 16 });
		}
		const bool run_f = f_size < want.size();
		RunResult rf;
		if(run_f) run_gpu(hardware, sd, pmin, pmax, 0, 0, 0, rf, false, f_size);

		bool ok = true;
		const RunResult *runs[6] = { &ra, &rb, &rc, &rd, &re, &rf };
		const char *labels[6] = { "A", "B", "C", "D", "E", "F" };
		const Expected &ex = expected[ci];
		const uint64_t want_ck[6] = { ex.ck_a, ex.ck_a, ex.ck_c, ex.ck_d, ex.ck_a, ex.ck_a };
		for(int r = 0; r < (run_f ? 6 : 5); ++r){
			const RunResult &R = *runs[r];
			const bool f_ok = (R.factors == want) && R.bad_lines == 0;
			const bool c_ok = (R.checksum == want_ck[r]) && (r != 1 || R.checksum == ra.checksum) && (r != 4 || (line_ok && resumed));
			if(!f_ok || !c_ok) ok = false;
			snprintf(out, sizeof(out), "  Run %s       Q=%-4u local size %-5u %6zu factors   checksum %016" PRIX64 "   %s  (%.1f s)\n",
				 labels[r], R.q, R.ls, R.factors.size(), R.checksum, (f_ok && c_ok) ? "ok  " : "FAIL", R.sec);
			snprintf(err, sizeof(err), "  Run %s       Q=%-4u local size %-5u %6zu factors   %s  (%.1f s)\n",
				 labels[r], R.q, R.ls, R.factors.size(), (f_ok && c_ok) ? "ok  " : "FAIL", R.sec);
			both(out, err);
			if(R.factors != want){
				snprintf(out, sizeof(out), "              factors differ from the reference (%zu expected):\n", want.size());
				both(out, out);
				report_diff(want, R.factors, cs.base);
			}
			if(R.bad_lines){
				snprintf(out, sizeof(out), "              the factor file has %d line(s) that are not factor or checksum lines\n", R.bad_lines);
				both(out, out);
			}
			if(R.checksum != want_ck[r] || (r == 1 && R.checksum != ra.checksum)){
				snprintf(out, sizeof(out), "              checksum differs: expected %016" PRIX64 "\n", want_ck[r]);
				both(out, "              checksum differs from the known value\n");
			}
			if(r == 4 && !e1_ok){
				snprintf(out, sizeof(out), "              the run of p up to %" PRIu64 " did not find the reference factors up to there (or chose another Q)\n", mid);
				both(out, out);
			}
			else if(r == 4 && !resumed) both("              the second run did not resume from the checkpoint\n",
							 "              the second run did not resume from the checkpoint\n");
			if(r == 4 && !line_ok) both("              the factor file does not end with the checksum line\n",
						   "              the factor file does not end with the checksum line\n");
			if(r == 5){
				snprintf(out, sizeof(out), "              factor array %u: %" PRIu64 " result reads, %" PRIu64 " after an overflow, segments down to %u primes\n",
					 R.numresults, R.reads, R.overflows, R.min_seg_primes);
				both(out, out);
			}
		}
		if(!ok) ++failed;
		msg("  Result      %s\n", ok ? "PASS" : "FAIL");

		snprintf(summary[ci], sizeof(summary[ci]), "  %2u  %s  %-58s %9zu terms %7zu factors  Q=%u",
			 (unsigned)(ci + 1), ok ? "PASS" : "FAIL", cs.what, terms, want.size(), ra.q);
	}

	remove(TEST_INPUT);
	remove(TEST_FACTORS);

	const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
	msg("\nSummary\n");
	for(size_t ci = 0; ci < NUM_CASES; ++ci) msg("%s\n", summary[ci]);
	if(failed){
		msg("Self test FAILED: %d of %u tests failed (%.1f s)\n", failed, (unsigned)NUM_CASES, sec);
		boinc_finish(EXIT_FAILURE);
	}
	msg("Self test passed: %u of %u tests (%.1f s)\n", (unsigned)NUM_CASES, (unsigned)NUM_CASES, sec);
}
