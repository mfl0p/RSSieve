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
	subseq.cpp - residue class maps and the choice of the subsequence modulus Q

	See subseq.h.  The functions here run on the host.  choose_subseq_q() repeats the
	setupprime / setupk / setuprecord logic of kernels/setup.cl with plain 64-bit modular
	arithmetic on a sample of primes, and picks the Q with the smallest modelled cost.
*/

#include <vector>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#include "subseq.h"

int cls_divoff[CLS_MOD+1];
uint32_t cls_words = 0;

typedef unsigned __int128 u128;

uint32_t *build_class_map(const int kcount, const uint32_t nmin, const uint32_t nmax,
			  const uint32_t *bitmap, const size_t words_per_sequence){
	uint32_t total = 0;
	for(int g = 1; g <= CLS_MOD; ++g){
		cls_divoff[g] = 0;
		if(CLS_MOD % g == 0){
			cls_divoff[g] = (int)total;
			total += g;
		}
	}
	cls_words = (total + 31) / 32;
	uint32_t *map = (uint32_t *)calloc((size_t)kcount * cls_words, sizeof(uint32_t));
	if(map == NULL){
		fprintf(stderr,"Error: out of memory (class map)\n");
		printf("Error: out of memory (class map)\n");
		exit(EXIT_FAILURE);
	}
	for(int k = 0; k < kcount; ++k){
		uint8_t c720[CLS_MOD] = {0};
		const uint32_t *bm = bitmap + (size_t)k * words_per_sequence;
		for(size_t w = 0; w < words_per_sequence; ++w){
			uint32_t word = bm[w];
			while(word){
				uint32_t b = __builtin_ctz(word);
				word &= word - 1;
				uint64_t n = (uint64_t)nmin + w*32 + b;
				if(n <= nmax) c720[n % CLS_MOD] = 1;
			}
		}
		uint32_t *km = map + (size_t)k * cls_words;
		for(int g = 1; g <= CLS_MOD; ++g){
			if(CLS_MOD % g) continue;
			for(int c = 0; c < CLS_MOD; ++c){
				if(c720[c]){
					uint32_t bit = cls_divoff[g] + (c % g);
					km[bit >> 5] |= 1u << (bit & 31);
				}
			}
		}
	}
	return map;
}

static inline int class_bit(const uint32_t *cls_map, int k, uint32_t g, uint32_t c){
	const uint32_t bit = cls_divoff[g] + c;
	return (cls_map[(size_t)k * cls_words + (bit >> 5)] >> (bit & 31)) & 1;
}

uint32_t subseq_max_targets(const uint32_t *cls_map, int kcount, uint32_t q){
	uint32_t total = 0;
	for(int k = 0; k < kcount; ++k)
		for(uint32_t c = 0; c < q; ++c)
			total += class_bit(cls_map, k, q, c);
	return total;
}

// Table bit i = 1 if the Jacobi symbol (s/r) == 1, r = 2i+1, for 0 <= i < M/2 (M = 4|s|, s squarefree).
// (s/r) for odd r is a character: with s = sign * 2^e * q_1...q_m (odd primes q_j), quadratic
// reciprocity gives (s/r) = (sign/r) (2/r)^e prod (q_j/r) = eps(r mod 8) * prod (r/q_j), where eps
// collects (-1/r), (2/r) and a -1 for each q_j == 3 (mod 4) when r == 3 (mod 4).  So each entry is a
// sign lookup times one quadratic residue lookup per q_j, with r mod q_j stepped by 2: no Jacobi
// symbol (a loop of divisions) per entry.  r with a factor in common with s gives 0 (bit clear),
// like the Jacobi symbol.
static void fill_character_table(int64_t s, uint32_t M, uint32_t *t){
	uint64_t a = (uint64_t)(s < 0 ? -s : s);
	const bool two = (a % 2 == 0);
	if(two) a /= 2;
	std::vector<uint32_t> q;
	for(uint64_t d = 3; d * d <= a; d += 2) if(a % d == 0){ q.push_back((uint32_t)d); a /= d; }
	if(a > 1) q.push_back((uint32_t)a);

	// eps for odd r mod 8
	int eps[8] = {0, 0, 0, 0, 0, 0, 0, 0};
	for(int r = 1; r < 8; r += 2){
		int e = 1;
		if(s < 0 && (r & 3) == 3) e = -e;			// (-1/r)
		if(two && (r == 3 || r == 5)) e = -e;			// (2/r)
		for(uint32_t qj : q) if((qj & 3) == 3 && (r & 3) == 3) e = -e;	// reciprocity
		eps[r] = e;
	}
	// (x/q_j) for 0 <= x < q_j: 0, +1 for a nonzero square, -1 otherwise
	std::vector<std::vector<int8_t>> qr(q.size());
	std::vector<uint32_t> res(q.size(), 1);		// r mod q_j, r = 1
	for(size_t j = 0; j < q.size(); ++j){
		qr[j].assign(q[j], -1);
		qr[j][0] = 0;
		for(uint64_t x = 1; x <= q[j] / 2; ++x) qr[j][x * x % q[j]] = 1;
		res[j] = 1 % q[j];
	}
	for(uint32_t i = 0; i < M / 2; ++i){
		int v = eps[(2*i + 1) & 7];
		for(size_t j = 0; j < q.size(); ++j){
			v *= qr[j][res[j]];
			res[j] += 2;
			if(res[j] >= q[j]) res[j] -= q[j];
		}
		if(v == 1) t[i >> 5] |= 1u << (i & 31);
	}
}

void build_legendre_tables(const int *klist, int kcount, legendre_tables_t *lt){
	uint64_t total_bits = 0;
	for(int k = 0; k < kcount; ++k){
		// signed squarefree part s of K' = -c*k: c = +1 (klist > 0) gives K' = -k
		uint64_t rest = (uint64_t)(klist[k] < 0 ? -(int64_t)klist[k] : klist[k]);
		uint64_t s = 1;
		for(uint64_t q = 2; q * q <= rest; ++q){
			int e = 0;
			while(rest % q == 0){ rest /= q; ++e; }
			if(e & 1) s *= q;
		}
		s *= rest;
		const uint64_t M = 4 * s;
		lt->mod[k] = 0;
		lt->off[k] = 0;
		lt->inv[k] = 0;
		const uint64_t bits = (M / 2 + 31) / 32 * 32;		// the table's size, whole 32-bit words
		if(bits > LSYM_MAX_BITS_PER_K || total_bits + bits > LSYM_MAX_BITS) continue;
		lt->mod[k] = (uint32_t)M;
		lt->off[k] = (uint32_t)(total_bits / 32);
		lt->inv[k] = UINT64_MAX / M;
		total_bits += bits;
	}
	lt->words = (uint32_t)(total_bits / 32);
	lt->bits = (uint32_t *)calloc(lt->words ? lt->words : 1, sizeof(uint32_t));
	if(lt->bits == NULL){
		fprintf(stderr,"Error: out of memory (quadratic character tables)\n");
		printf("Error: out of memory (quadratic character tables)\n");
		exit(EXIT_FAILURE);
	}
	for(int k = 0; k < kcount; ++k){
		const uint32_t M = lt->mod[k];
		if(!M) continue;
		const int64_t s = (klist[k] > 0) ? -(int64_t)(M / 4) : (int64_t)(M / 4);
		// bit i: (s/r) == 1 for r = 2i+1.  Residues r sharing a factor with s only occur for p | k,
		// which setupk handles first.
		fill_character_table(s, M, lt->bits + lt->off[k]);
	}
}

char *legendre_table_constants(const legendre_tables_t *lt, int kcount){
	const size_t size = (size_t)kcount * 64 + 256;
	char *buf = (char *)malloc(size);
	if(buf == NULL){
		fprintf(stderr,"Error: out of memory (quadratic character constants)\n");
		printf("Error: out of memory (quadratic character constants)\n");
		exit(EXIT_FAILURE);
	}
	size_t o = 0;
	o += snprintf(buf + o, size - o, "__constant uint lsym_mod[%d] = {", kcount);
	for(int k = 0; k < kcount; ++k) o += snprintf(buf + o, size - o, "%u%s", lt->mod[k], (k+1 < kcount) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n__constant uint lsym_off[%d] = {", kcount);
	for(int k = 0; k < kcount; ++k) o += snprintf(buf + o, size - o, "%u%s", lt->off[k], (k+1 < kcount) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n__constant ulong lsym_inv[%d] = {", kcount);
	for(int k = 0; k < kcount; ++k) o += snprintf(buf + o, size - o, "%" PRIu64 "UL%s", lt->inv[k], (k+1 < kcount) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n");
	return buf;
}

static uint32_t gcd32(uint32_t a, uint32_t b){
	while(b){ uint32_t t = a % b; a = b; b = t; }
	return a;
}

static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t p){
	return (uint64_t)((u128)a * b % p);
}

static uint64_t powmod(uint64_t x, uint64_t e, uint64_t p){
	uint64_t r = 1;
	x %= p;
	while(e){
		if(e & 1) r = mulmod(r, x, p);
		x = mulmod(x, x, p);
		e >>= 1;
	}
	return r;
}

// deterministic for 64-bit n
static int is_prime64(uint64_t n){
	if(n < 2) return 0;
	static const uint64_t small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
	for(int i = 0; i < 12; ++i){
		if(n % small[i] == 0) return n == small[i];
	}
	uint64_t d = n - 1;
	int s = 0;
	while(!(d & 1)){ d >>= 1; ++s; }
	static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
	for(int i = 0; i < 7; ++i){
		uint64_t a = bases[i] % n;
		if(!a) continue;
		uint64_t x = powmod(a, d, n);
		if(x == 1 || x == n-1) continue;
		int r;
		for(r = 1; r < s; ++r){
			x = mulmod(x, x, n);
			if(x == n-1) break;
		}
		if(r == s) return 0;
	}
	return 1;
}

// Parallel time model of the giant kernel for one prime: the same search over m as setuprecord in
// kernels/setup.cl, returning the cost of the m and M it picks.  Keep the two in step.
static uint64_t bsgs_cost(uint32_t num_u, uint32_t S, uint32_t ls, uint32_t maxm, uint32_t cb, uint32_t cg){
	const uint32_t m_cap = (num_u < maxm) ? num_u : maxm;
	const uint32_t max_baby_rounds = (m_cap + ls - 1) / ls;
	uint64_t best = UINT64_MAX;
	for(uint32_t baby_rounds = 1; baby_rounds <= max_baby_rounds; ++baby_rounds){
		uint32_t m = baby_rounds * ls;
		if(m > m_cap) m = m_cap;
		const uint32_t M = (num_u + m - 1) / m;
		const uint64_t pairs = (uint64_t)S * M;			// (target, giant step) pairs, in LS equal chunks
		if(pairs > 0x7FFFFFFFull) continue;		// as setuprecord: S*M < 2^31
		const uint64_t giant_rounds = (pairs + ls - 1) / ls;
		const uint64_t cost = (uint64_t)baby_rounds * cb + giant_rounds * cg;
		if(cost < best) best = cost;
	}
	return best;
}

// per sample prime, per k: residue class h (mod d), or -1 if the k has no solutions
typedef struct {
	uint32_t d, d720;
	int32_t h[MAX_SEQUENCES];
	uint32_t R;		// the component part of p-1 (capped at 2^32-1, only compared with 2)
	int base_qr;		// (b/p) == 1
	int8_t chr[MAX_SEQUENCES];	// (K'/p), 0 if p | k
} sample_t;

// component primes and their largest powers, the same list the setup kernels get
// (sized for every prime up to COMP_MAX_PRIME, so raising it cannot overflow the arrays)
#define COMP_LIST_SIZE (COMP_MAX_PRIME/2 + 2)
static uint32_t comp_prime[COMP_LIST_SIZE], comp_max_power[COMP_LIST_SIZE];
static int num_components = 0;

static void init_components(void){
	if(num_components) return;
	for(uint32_t q = 2; q <= COMP_MAX_PRIME; ++q){
		int isp = 1;
		for(uint32_t d = 2; d * d <= q; ++d) if(q % d == 0) isp = 0;
		if(!isp) continue;
		comp_prime[num_components] = q;
		comp_max_power[num_components] = (q == 2) ? 64 : (q == 3) ? 27 : (q == 5) ? 25 : (q == 7) ? 49 : q;
		++num_components;
	}
}

char *component_constants(void){
	init_components();
	const size_t size = 256 + (size_t)num_components * 64;	// 4 arrays, at most 23 characters per entry
	char *buf = (char *)malloc(size);
	if(buf == NULL){
		fprintf(stderr,"Error: out of memory (component constants)\n");
		printf("Error: out of memory (component constants)\n");
		exit(EXIT_FAILURE);
	}
	size_t o = 0;
	o += snprintf(buf + o, size - o, "#define NUM_COMPONENTS %d\n#define MAX_ACTIVE_COMPONENTS %d\n", num_components, MAX_ACTIVE_COMPONENTS);
	o += snprintf(buf + o, size - o, "__constant uint comp_prime[%d] = {", num_components);
	for(int c = 0; c < num_components; ++c) o += snprintf(buf + o, size - o, "%u%s", comp_prime[c], (c+1 < num_components) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n__constant uint comp_max_power[%d] = {", num_components);
	for(int c = 0; c < num_components; ++c) o += snprintf(buf + o, size - o, "%u%s", comp_max_power[c], (c+1 < num_components) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n__constant ulong comp_qinv[%d] = {", num_components);
	for(int c = 0; c < num_components; ++c){
		uint64_t inv = 0;
		const uint64_t q = comp_prime[c];
		if(q & 1){
			inv = q;				// q^-1 mod 2^64 by Newton iteration
			for(int i = 0; i < 6; ++i) inv *= 2 - q * inv;
		}
		o += snprintf(buf + o, size - o, "%" PRIu64 "UL%s", inv, (c+1 < num_components) ? "," : "");
	}
	o += snprintf(buf + o, size - o, "};\n__constant ulong comp_qlim[%d] = {", num_components);
	for(int c = 0; c < num_components; ++c)
		o += snprintf(buf + o, size - o, "%" PRIu64 "UL%s", UINT64_MAX / comp_prime[c], (c+1 < num_components) ? "," : "");
	o += snprintf(buf + o, size - o, "};\n");
	return buf;
}

// Repeats setupprime and the residue class part of setupk.  Returns 0 if p is not used.
// A component is left out when d*o_i*720 would pass 2^31: the kernel uses its QSUB there, the
// model the largest Q, which differs only for rare primes with a very large d.
static int sample_prime(uint64_t p, const int *klist, int kcount, uint32_t base, sample_t *s){
	if(base % p == 0) return 0;
	init_components();
	uint32_t mods[MAX_ACTIVE_COMPONENTS], qs[MAX_ACTIVE_COMPONENTS], orders[MAX_ACTIVE_COMPONENTS];
	uint64_t gens[MAX_ACTIVE_COMPONENTS], exps[MAX_ACTIVE_COMPONENTS];
	uint64_t R = 1, E = p - 1;
	int nc = 0;
	for(int c = 0; c < num_components && nc < MAX_ACTIVE_COMPONENTS; ++c){
		uint32_t m = 1;
		while(m * comp_prime[c] <= comp_max_power[c] && E % comp_prime[c] == 0){ E /= comp_prime[c]; m *= comp_prime[c]; }
		if(m > 1 || c == 0){ mods[nc] = m; qs[nc] = comp_prime[c]; R *= m; ++nc; }
	}
	for(int c = 0; c < nc; ++c){
		uint64_t e = 1;
		for(int c2 = 0; c2 < nc; ++c2) if(c2 != c) e *= mods[c2];
		exps[c] = e;
	}
	const uint64_t T = powmod(base, E, p);
	uint32_t d = 1, d720 = 1;
	int used = 0;
	for(int c = 0; c < nc; ++c){
		const uint64_t g = powmod(T, exps[c], p);
		uint32_t o = 1;
		uint64_t probe = g;
		while(probe != 1 && o < mods[c]){ probe = powmod(probe, qs[c], p); o *= qs[c]; }
		if(probe != 1) return 0;			// composite
		if(c && (uint64_t)d * o * 720 > (1ull << 31)) continue;
		mods[used] = mods[c]; exps[used] = exps[c]; gens[used] = g; orders[used] = o;
		const uint32_t cp = (qs[c] == 2) ? 16 : (qs[c] == 3) ? 9 : (qs[c] == 5) ? 5 : 1;
		d720 *= (o < cp) ? o : cp;
		d *= o;
		++used;
	}
	s->d = d;
	s->d720 = d720;
	s->R = (R > UINT32_MAX) ? UINT32_MAX : (uint32_t)R;	// only compared with 2
	s->base_qr = (orders[0] < mods[0]);
	for(int k = 0; k < kcount; ++k){
		s->h[k] = -1;
		s->chr[k] = 0;
		const int ks = klist[k];
		const uint64_t ka = (uint64_t)(ks < 0 ? -ks : ks) % p;
		if(!ka) continue;
		const uint64_t kp = (ks > 0) ? p - ka : ka;		// K' = -c*k
		s->chr[k] = (powmod(kp, (p - 1) / 2, p) == 1) ? 1 : -1;
		const uint64_t z = powmod(kp, E, p);
		uint32_t h = 0, crt = 1;
		int ok = 1;
		for(int c = 0; c < used && ok; ++c){
			const uint64_t zi = (exps[c] == 1) ? z : powmod(z, exps[c], p);
			const uint32_t o = orders[c];
			if(o == 1){ if(zi != 1) ok = 0; continue; }
			if(powmod(zi, o, p) != 1){ ok = 0; break; }
			uint64_t gp = 1;
			uint32_t dl = 0;
			while(dl < o && gp != zi){ gp = mulmod(gp, gens[c], p); ++dl; }
			if(dl == o){ ok = 0; break; }
			const uint32_t res = (o - dl) % o;
			uint32_t t = 0;
			while((h + crt*t) % o != res) ++t;
			h += crt*t;
			crt *= o;
		}
		if(ok) s->h[k] = (int32_t)h;
	}
	return 1;
}

static const uint32_t q_candidates[] = {
	1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 15, 16, 18, 20, 24, 30, 36, 40, 45, 48,
	60, 72, 80, 90, 120, 144, 180, 240, 360, 720 };
#define NUM_Q (sizeof(q_candidates)/sizeof(q_candidates[0]))

int subseq_q_valid(uint32_t q){
	for(size_t i = 0; i < NUM_Q; ++i) if(q_candidates[i] == q) return 1;
	return 0;
}
#define NUM_SAMPLES 1000
// Setup cost per prime, in the units of cb and cg, divided by 8*ls (the setup kernels spread their
// work over the GPU).  Fitted to benchmark runs on an RTX 5090 (local size 256): a 78 sequence
// base 5 file at p = 8e16 and a 20 sequence PSP file from p = 3, sharing the weights.  A target costs
// about 0.25 giant-step units (setupk, setuprecord, setuptargets and the giant kernel's per-target
// work), a subsequence check about 0.01.  Any CHECK 20 with TARGET 100..600 picks the fastest Q on
// both files; 450 is near the fitted cost.
#define SETUP_CHECK_COST 20	// one subsequence check (setupk and setuptargets scan its class bit)
#define SETUP_TARGET_COST 450	// one BSGS target

uint32_t choose_subseq_q(const int *klist, int kcount, uint32_t base, uint32_t nmin, uint32_t nmax,
			 uint64_t pmin, const uint32_t *cls_map, uint32_t forced_q,
			 uint32_t *tmax, double *mean_targets, int verbose){

	// The plan the giant kernel runs is fixed (PLAN_LS, PLAN_MAXM, BABY_COST, GIANT_COST), so this
	// choice is the same on every device.  The cost is summed in integers, scaled by 8*PLAN_LS, so
	// every compiler and CPU gets the same Q (a floating point sum could round differently and flip
	// a near tie, and then two correct results would carry different checksums).
	const uint32_t ls = PLAN_LS, maxm = PLAN_MAXM, cb = BABY_COST, cg = GIANT_COST;

	// forced_q (the self test): only that Q is modelled, for its mean targets per prime (the
	// target pool size)

	// sample primes from pmin
	sample_t *samples = (sample_t *)malloc(NUM_SAMPLES * sizeof(sample_t));
	if(samples == NULL){
		fprintf(stderr,"Error: out of memory (Q samples)\n");
		printf("Error: out of memory (Q samples)\n");
		exit(EXIT_FAILURE);
	}
	int ns = 0;
	uint64_t p = (pmin < 1000) ? 1000 : pmin;
	p |= 1;
	while(ns < NUM_SAMPLES && p < UINT64_MAX - 2){
		if(is_prime64(p) && sample_prime(p, klist, kcount, base, &samples[ns])) ++ns;
		p += 2;
	}

	if(verbose){
		// K'^E powmods in setupk: (prime, k) pairs with R > 2, without and with the quadratic
		// character shortcut (b QR and K' not, or the parity of n given by (K'/p) has no terms)
		uint64_t need = 0, after = 0;
		for(int i = 0; i < ns; ++i){
			const sample_t *s = &samples[i];
			for(int k = 0; k < kcount; ++k){
				if(!s->chr[k] || s->R == 2) continue;
				++need;
				if(s->base_qr){ if(s->chr[k] < 0) continue; }
				else if(!class_bit(cls_map, k, 2, (s->chr[k] > 0) ? 0 : 1)) continue;
				++after;
			}
		}
		printf("\nQ model (-v)\n  The quadratic character test skips %.1f%% of the K'^E powmods in setupk\n",
		       need ? 100.0 * (need - after) / need : 0.0);
	}

	const uint32_t n_range = nmax - nmin + 1;
	uint64_t best_cost = 0;
	uint32_t best_q = 1, best_tmax = subseq_max_targets(cls_map, kcount, 1);
	double best_mean = 0;

	if(verbose) printf("  Modelled GPU cost per prime, relative to Q=1:\n");
	uint64_t cost_q1 = 0;

	for(size_t qi = 0; qi < NUM_Q; ++qi){
		const uint32_t q = q_candidates[qi];
		if(forced_q && q != forced_q) continue;
		const uint32_t qtmax = subseq_max_targets(cls_map, kcount, q);

		uint64_t total = 0;		// sum over the samples, in units of 1/(8*PLAN_LS)
		uint64_t total_S = 0;
		for(int i = 0; i < ns; ++i){
			const sample_t *s = &samples[i];
			const uint32_t n_sub = q / gcd32(s->d, q);			// D/d
			const uint32_t D = s->d * n_sub;
			const uint32_t G = s->d720 / gcd32(s->d720, q) * q;		// lcm(d720, q), divides 720
			uint32_t S = 0, checks = 0;
			for(int k = 0; k < kcount; ++k){
				if(s->h[k] < 0) continue;
				const uint32_t hoff = ((uint32_t)s->h[k] + s->d - (nmin % s->d)) % s->d;
				if(hoff > nmax - nmin) continue;		// no n of the class in range
				uint32_t n_sub_k = (nmax - nmin - hoff) / s->d + 1;	// subsequences that start in range
				if(n_sub_k > n_sub) n_sub_k = n_sub;
				for(uint32_t j = 0; j < n_sub_k; ++j){
					++checks;
					const uint64_t n0 = (uint64_t)nmin + hoff + (uint64_t)j * s->d;
					if(class_bit(cls_map, k, G, (uint32_t)(n0 % G))) ++S;
				}
			}
			total_S += S;
			// setup work is spread over all work-items of the GPU, the giant kernel works one
			// prime per work-group: the checks and targets cost SETUP_*_COST / (8*ls) each
			total += (uint64_t)checks * SETUP_CHECK_COST + (uint64_t)S * SETUP_TARGET_COST;
			if(S){
				const uint32_t num_u = (n_range + D - 1) / D;
				// BSGS plus a per record fixed cost (start powers, table clear, barriers)
				total += (bsgs_cost(num_u, S, ls, maxm, cb, cg) + 2 * cb) * (8 * (uint64_t)ls);
			}
		}
		if(q == 1) cost_q1 = total;
		if(verbose) printf("    Q=%-3u  %.3f  (at most %u targets per prime)\n", q, cost_q1 ? (double)total / (double)cost_q1 : 1.0, qtmax);
		// prefer smaller Q unless the gain is at least 1%
		if(forced_q || qi == 0 || total * 100 < best_cost * 99){
			best_cost = total;
			best_q = q;
			best_tmax = qtmax;
			best_mean = ns ? (double)total_S / ns : 0;
		}
	}

	free(samples);
	*tmax = best_tmax;
	*mean_targets = best_mean;
	return best_q;
}
