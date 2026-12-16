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

	Common kernel functions
	Bryan Little, Nov 30 2026

*/
// declare work-group local variables with LOCAL (lets the CPU test emulator map them to shared statics)
#ifndef LOCAL
#define LOCAL __local
#endif

// Helper functions are static inline.  OpenCL C 1.1 has no static storage class (from OpenCL C 1.2), and
// a plain inline function there has C99 semantics (no definition is emitted for a call that is not
// inlined, so the program can fail to link): under OpenCL C 1.1 they are ordinary functions.
// __OPENCL_C_VERSION__ is defined by compilers for OpenCL 1.2 and later (also with -cl-std=CL1.1), an
// OpenCL 1.0/1.1 compiler defines only __OPENCL_VERSION__, and neither is defined for the C++ build of
// the CPU tests (emu/).
#if defined(__OPENCL_C_VERSION__)
	#if __OPENCL_C_VERSION__ < 120
		#define STATIC_INLINE
	#else
		#define STATIC_INLINE static inline
	#endif
#elif defined(__OPENCL_VERSION__)
	#define STATIC_INLINE
#else
	#define STATIC_INLINE static inline
#endif

// per-prime record written by setup kernel, read by giant kernel
// BSGS runs in base B = BASE^D over n = NMIN + hoff + D*u, u in [0, m*M), D = lcm(d, QSUB)
// baby table holds Binv^j for 0 <= j < m, giant step multiplies by B^m
typedef struct {
	ulong p, q, one;
	ulong binv;		// B^-1, montgomery
	ulong bm;		// B^m, montgomery
	uint d, m, M, S;	// subsequence modulus D, baby steps, giant steps, number of targets
	uint toff;		// start of this prime's S targets in the target pool g_kd (setuprecord)
	uint pad;
} prec;

// per (prime, target) data: one target per k and subsequence
typedef struct {
	ulong tgt;		// K' * BASE^(NMIN+hoff), montgomery, K' = -c*k
	uint kidx;		// index into klist
	uint hoff;		// n = NMIN + hoff (mod D)
} kd;

typedef struct {
	ulong p;
	int n;
	int k;
} factor;

STATIC_INLINE ulong invert(ulong p){
	ulong p_inv = 1, prev = 0;
	while (p_inv != prev) { prev = p_inv; p_inv *= 2 - p * p_inv; }
	return p_inv;
}

// montgomery multiplication a*b*2^-64 mod p, q = p^-1 mod 2^64:
// t = a*b, m = lo(t)*q, result = hi(t) - hi(m*p) (+ p if negative).  lo(t) == lo(m*p), so no carry.
// Needs an odd p and a*b < p*2^64; then hi(t) - hi(m*p) is in (-p, p) and the result is fully
// reduced, in [0, p).  Operands below p meet the bound, and so does one unreduced operand when the
// other is below p (setupprime: m_mul(BASE, r_squared), BASE < 2^64).
// NVIDIA (__NV_CL_C_VERSION, defined by NVIDIA's OpenCL compiler): the same steps in inline PTX on 32-bit limbs with carry
// chains: the full 128-bit a*b in 9 instructions, m in 4, hi(m*p) in 8 (its lowest word is not
// formed, only its carries), and the subtract with the borrow as a mask for the + p in 7.
STATIC_INLINE ulong m_mul(ulong a, ulong b, ulong p, ulong q){
#if defined(__NV_CL_C_VERSION)
	ulong r;
	asm("{\n\t"
		".reg .u32 a0, a1, b0, b1, p0, p1, q0, q1, t0, t1, t2, t3, m0, m1, u1, u2, u3, k, z;\n\t"
		"mov.b64 {a0, a1}, %1;\n\t"
		"mov.b64 {b0, b1}, %2;\n\t"
		"mov.b64 {p0, p1}, %3;\n\t"
		"mov.b64 {q0, q1}, %4;\n\t"
		"mov.u32 z, 0;\n\t"
		// t = a * b, 128 bits in t0..t3
		"mul.lo.u32 t0, a0, b0;\n\t"
		"mul.hi.u32 t1, a0, b0;\n\t"
		"mad.lo.cc.u32 t1, a0, b1, t1;\n\t"
		"madc.hi.u32 t2, a0, b1, z;\n\t"
		"mad.lo.cc.u32 t1, a1, b0, t1;\n\t"
		"madc.hi.cc.u32 t2, a1, b0, t2;\n\t"
		"addc.u32 t3, z, z;\n\t"
		"mad.lo.cc.u32 t2, a1, b1, t2;\n\t"
		"madc.hi.u32 t3, a1, b1, t3;\n\t"
		// m = lo64(t) * q mod 2^64
		"mul.lo.u32 m0, t0, q0;\n\t"
		"mul.hi.u32 m1, t0, q0;\n\t"
		"mad.lo.u32 m1, t0, q1, m1;\n\t"
		"mad.lo.u32 m1, t1, q0, m1;\n\t"
		// (u2, u3) = hi64(m * p)
		"mul.hi.u32 u1, m0, p0;\n\t"
		"mad.lo.cc.u32 u1, m0, p1, u1;\n\t"
		"madc.hi.u32 u2, m0, p1, z;\n\t"
		"mad.lo.cc.u32 u1, m1, p0, u1;\n\t"
		"madc.hi.cc.u32 u2, m1, p0, u2;\n\t"
		"addc.u32 u3, z, z;\n\t"
		"mad.lo.cc.u32 u2, m1, p1, u2;\n\t"
		"madc.hi.u32 u3, m1, p1, u3;\n\t"
		// r = hi64(t) - hi64(m*p), + p if it borrowed
		"sub.cc.u32 t2, t2, u2;\n\t"
		"subc.cc.u32 t3, t3, u3;\n\t"
		"subc.u32 k, z, z;\n\t"
		"and.b32 u2, p0, k;\n\t"
		"and.b32 u3, p1, k;\n\t"
		"add.cc.u32 t2, t2, u2;\n\t"
		"addc.u32 t3, t3, u3;\n\t"
		"mov.b64 %0, {t2, t3};\n\t"
		"}"
		: "=l"(r) : "l"(a), "l"(b), "l"(p), "l"(q));
	return r;
#else
	ulong lo = a*b;
	ulong hi = mul_hi(a,b);
	ulong m = lo * q;
	ulong mp = mul_hi(m,p);
	ulong r = hi - mp;
	return ( hi < mp ) ? r + p : r;
#endif
}

STATIC_INLINE ulong add(ulong a, ulong b, ulong p){
	ulong r;
	ulong c = (a >= p - b) ? p : 0;
	r = a + b - c;
	return r;
}

// general left to right powmod x^e mod P, any 64 bit exponent including 0 and 1
// The accumulator starts at x for the leading 1 bit; the other bits are read from a left aligned
// copy s = (e << clz(e)) << 1: each step squares, multiplies by x if the sign bit of s is set, and
// shifts s, so a bit costs one test of the high word and a shift, with a counted loop.
STATIC_INLINE ulong powm(ulong x, ulong e, ulong p, ulong q, ulong one) {
	if(!e) return one;
	const uint lz = clz(e);
	ulong s = (e << lz) << 1;		// the bits after the leading one, left aligned
	ulong a = x;
	for(uint nb = 63 - lz; nb; --nb){
		a = m_mul(a,a,p,q);
		if((long)s < 0) a = m_mul(a,x,p,q);
		s <<= 1;
	}
	return a;
}


/*
	Work checksum (see README, Checksum).  Every prime and every setupk K'^E result is hashed with
	ck_mix and every baby and giant step value is added as it is, to a 64-bit sum.  The values are the same on every device
	(fully reduced mod p, montgomery R = 2^64, and the BSGS plan is fixed), and the sum does not
	depend on the order, so two correct runs give the same checksum.
*/
// hash of one 64-bit value: one multiply and two xorshifts
STATIC_INLINE ulong ck_mix(ulong x){
	x ^= x >> 31;
	x *= 0x9E3779B97F4A7C15UL;
	return x ^ (x >> 29);
}

// Add a 64-bit value to a 64-bit sum kept as two 32-bit words {lo, hi}, with 32-bit atomics only
// (no 64-bit atomic extension needed).  Each add carries into hi exactly when lo wraps, so the
// total is exact mod 2^64 in any order.
STATIC_INLINE void ck_add_local(__local uint *sum, ulong v){
	const uint lo = (uint)v;
	const uint old = atomic_add(&sum[0], lo);
	atomic_add(&sum[1], (uint)(v >> 32) + ((uint)(old + lo) < old ? 1u : 0u));
}
STATIC_INLINE void ck_add_global(__global uint *sum, ulong v){
	const uint lo = (uint)v;
	const uint old = atomic_add(&sum[0], lo);
	atomic_add(&sum[1], (uint)(v >> 32) + ((uint)(old + lo) < old ? 1u : 0u));
}

