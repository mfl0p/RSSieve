# RSSieve

RSSieve by Bryan Little

A BOINC enabled OpenCL Riesel Sierpinski Sieve for multiple sequences k*b^n+-1 using the Baby-Step Giant-Step algorithm.

A GPU adaptation of sr5sieve by Geoffrey Reynolds

## Requirements

* OpenCL v1.1
* 64 bit operating system

## Search limits

Sequences k*b^n+c, searched for factors p:

| | Limit |
|---|---|
| p | 3 <= pmin <= p <= pmax < 2^64 (-p and -P, the range is inclusive) |
| k | 1 <= k < 2^31 |
| b | 2 <= b < 2^31, not a perfect power, the same for every sequence in the file |
| n | 1 <= n < 2^31 |
| c | +1 or -1 |
| sequences | at most 512 (MAX_SEQUENCES in subseq.h), each k with each c at most once |

The GPU keeps one bit per n of the file's n range for every sequence (the n range buffer): 512
sequences over a 25M n range need about 1.6 GB (1.49 GiB), plus bitmap alignment padding.  It must fit in
one GPU allocation; if it does not, the program stops at start-up with "too many sequences for this GPU" and the size it needed.

## How it works

1. Search parameters are given on the command line, with an sr2sieve/sr5sieve style ABCD input file.
2. A segment of sieve primes is generated on the GPU, about 1024 primes per compute unit.
3. Four setup kernels prepare the primes, in this order.  setupprime (one work-item per prime)
   computes the per-prime constants.  setupk (two (prime, k) pairs per work-item) applies the
   quadratic character test, packs the pairs that pass into a local list so the K'^E powmods run
   on full warps, then uses power residue classes to restrict each k to a single residue class
   n == h (mod d) or eliminate it, splits that class into the subsequences present in the original input
   (one BSGS target each) and reserves their slots.  setuprecord (one work-item per prime) places
   the prime's targets in the target pool, chooses the baby and giant step counts and writes the
   prime's BSGS record.  setuptargets (four (prime, k) pairs per work-item, packed like setupk)
   writes the targets.  See the sections below.
4. The giant kernel tests the segment's primes for factors using the Baby-Step Giant-Step algorithm in
   base b^D, D = lcm(d, Q).  It runs a fixed number of persistent work-groups (8 per compute unit) that take primes
   from a work queue on the GPU until the segment is done.
5. The clearfactors kernel removes the terms factored in this segment from the candidate bitmap.
6. Repeat #2-5 until checkpoint.  Gather and verify factors from GPU.
7. Report any factors in the factors file, and with -checksum argument the work checksum (see Checksum).

### Segment queue

The host does not wait for a segment before queuing the next.  Each segment's kernels (clearn,
addsmallprimes below p = 800, getsegprimes, the four setup kernels, giant, clearfactors) go into
one in-order OpenCL queue, the host moves its p to the end of the segment and goes on with the next
one.  This is intended to keep the GPU busy between launches.

Segments are queued in batches:

* With the first segment of a batch the host also queues a command with an event.  When the -p
  argument is below 2^32 this is a non-blocking read of the GPU counters (primes in the segment,
  the largest prime count, the factor count).  When -p is 2^32 or above it is a marker, because on
  Windows the read event caused high CPU usage.  The choice is made once for the whole run.
* When the batch holds queue_target segments, the host waits on that event, that is until the
  batch's first segment has finished, so about queue_target-1 segments are still queued while it
  waits.  The wait polls the event every millisecond and sleeps in between, so a GPU run costs
  almost no CPU time.
* queue_target starts at 2 and then adapts to the GPU: the time between the ends of two batches'
  first segments, divided by the segments the GPU ran in between, is the time per segment, and
  queue_target is set to about 0.1 second of segments (at least 2, at most 1000).  A fast GPU gets
  long batches and few waits, and a slow one short batches.  The 0.1 second is a target, not an
  upper bound: segment times vary and the batch size is at least 2.

The counters read with the event also guard the factor array: factors found since the last
checkpoint stay on the GPU.  When a batch counter read shows that more than half of the array is
used, a checkpoint is triggered.  The remaining space is intended to hold the factors from the
segments still queued, but this is not a guaranteed bound.  This check only runs when -p is below
2^32.  With a marker there is no counter read, and the factor array is only bounded by the 1 minute
checkpoint; factors are sparse at that size of p.  A factor array overflow is detected and reported
as an error in either case.

A checkpoint is made about every minute, or when the half-full factor array check triggers.  The
host waits for the batch, then drains the queue (a marker command and a wait for it), reads the factors and the
checksum from the GPU, writes them to the factor file and the checkpoint file, and queues
clearresult to reset the GPU counters.  The batch timing then starts again, since the queue was
empty.  At the end of the range the queue is drained the same way for the last results.

The status line and BOINC's fraction done are updated every 2 seconds from the host's p, the end
of the last segment queued.  This can be ahead of the work completed on the GPU, with a target
queue depth of about 0.1 second.

### Power residue classes

For a prime p let R be the part of p-1 made of the prime powers q^a with q <= 97 (COMP_MAX_PRIME
in subseq.h), each q^a capped at 2^6, 3^3, 5^2, 7^2 and q for larger q (so a <= 6, 3, 2, 2 and 1),
and T = b^((p-1)/R).  T has order d | R, the product of the component orders o_i (but see the
components left out below: d is then the product of the orders kept, a divisor of the order of T).
Each k is written as K'*b^n == 1 (mod p) with K' = -c*k, so no modular inverse of k is needed.
With z = K'^((p-1)/R), a solution requires z in <T>, and then n == -dlog_T(z) modulo the order of T.
setupk does not compute that full discrete log: it solves one per component kept, by stepping that
component's generator (order at most 97, so no tables are needed), and combines them by the CRT
into n == h (mod d), d the product of the orders kept.  Each component divides the n range of a k by o_i,
which in an ideal BSGS (same number of targets, free choice of baby and giant steps) cuts the work
by about sqrt(o_i); the actual gain also depends on how many k pass the test, on Q, on the
baby step table size and on the GPU.  A component is left out when d*o_i*Q would
pass 2^31 (so D = lcm(d, Q) stays below 2^31; the start-up Q model tests with Q = 720).  The class
n == h (mod d) of the components kept is still a necessary condition, only a weaker one.
All of this, and the quadratic character test below, assumes p is prime (Euler's criterion, a cyclic
group mod p).  For a composite modulus, a base 2 strong pseudoprime that passes setupprime, the
tests can drop or keep a k wrongly: that can only lose composite divisors, whose prime factors are
searched themselves if they are within the requested p range.  Every reported factor is verified
on the CPU.  A class whose first n is above NMAX is not searched (d can exceed the n range).

Before the powmod z = K'^E, setupk checks the quadratic character (K'/p).  With s the squarefree part
of K' (K' with its square factors removed), (K'/p) = (s/p) depends only on p mod 4|s|, so the host
builds a table of it for each k, indexed by p mod 4|s|.  A k whose table would be larger than 2 MiB
(|s| above about 8.4 million), or would exceed the combined 16 MiB table budget, has no table:
setupk computes the Jacobi symbol (k/p) and multiplies it by (-1/p) when K' = -k.
K'*b^n == 1 needs (K'/p)*(b/p)^n == 1, so the k is dropped if b is a quadratic residue and K' is not, or if (K'/p) fixes the parity of n and that parity has no terms
in the original input.  On base 5 inputs with one parity per k this skips about half of the powmods.
The subsequence check below removes the classes that have no terms in the original input file.

### Subsequences

The input file usually has terms in only some residue classes of n.  Each k is split into
subsequences n == r (mod Q), with Q a divisor of 720, and only subsequences that have terms in
the original input are searched.  The residue-class maps are built before checkpoint recovery and
remain fixed throughout the run.  The candidate bitmap, in contrast, is updated as terms are
factored.  For a prime with power residue class
modulus d the BSGS runs in base B = b^D, D = lcm(d, Q): a k in class n == h (mod d) becomes one BSGS
target for each of the D/d subsequences n == h + j*d (mod D) whose class mod gcd(D,720) has
terms in the original input.  All targets of a prime share one baby step table, and each target
only covers L/D values of n.

Q is chosen at start-up (subseq.cpp): the setup kernels' residue class logic runs on the CPU for
up to 1000 usable primes starting at max(pmin, 1000), skipping primes that divide the base.
A larger Q replaces the current choice only if its modelled cost is more than 1% lower.
Q = 1 is the plain residue class method.  The model uses only integer arithmetic and the fixed
BSGS plan (PLAN_LS, PLAN_MAXM), not the device, so Q depends only on the input file, -p and the program version:
every computer running a work unit uses the same Q.  On a 78 sequence base 5 file (n = 7M to 25M)
at p = 8.06e16, Q = 60 has about 0.42 of the modelled GPU time per prime of Q = 1.  Use -v to print
the model for every Q.

The target pool is sized from the modelled mean number of targets per prime, with a safety margin
(TPOOL_MARGIN), capped at the worst-case target count.  The segment size is reduced when necessary
to fit the device allocation limits and the 32-bit pool counter.  The mean-based pool size is an
estimate, not a guaranteed bound; a target pool overflow is detected and reported as an error.

### Baby/giant step balance

The number of baby steps m and giant steps M is chosen per prime (setuprecord) from the number of
BSGS targets S and the range L/D, minimising the parallel run time of a 256 work-item work-group
(PLAN_LS in subseq.h) with at most 4096 baby steps (PLAN_MAXM).  This plan is the same on every
device, whatever work-group size the giant kernel actually runs with, so every device computes the
same baby and giant steps (see Checksum).  Giant steps are spread over the
work-group as (target, giant step) pairs: the S*M pairs are cut into LS equal contiguous chunks,
one per work-item, so a work-item does at most ceil(S*M/LS) giant steps for any S (a chunk that reaches
the end of a target continues with the next one).  The pairs are counted in 32 bits, so the plan only
uses an m with S*M < 2^31; the largest m always meets this for up to MAX_SEQUENCES sequences.
The hash table uses buckets of four 16-bit fingerprints in local memory (one 8-byte read per lookup
in the common case) with the 16-bit baby step index in global memory.  The table has 2048 buckets (16KB) and is kept at most
50% full, so up to 4096 baby steps per prime.  The program stops with an error if the device cannot
give the giant kernel this table in local memory.  Every kernel is limited to 32KB of local memory.

### Checksum

Under BOINC two computers run the same work unit, and the validator has to tell that both did the
whole sieve.  With -checksum, the last line of the factor file is a 64-bit checksum in hex (16
digits), on its own line after the factors or after "no factors".  Without -checksum (the default) the factor file
has only the factors or "no factors"; the checksum is always computed and printed to stdout at
the end of a standalone run (not to stderr.txt).  It is the sum mod 2^64 of:

* a hash of every sieve prime in [-p, -P] that is searched (setupk),
* a hash of z = K'^E of every (prime, k) pair that passes the quadratic character test (setupk),
* every baby step value B^-j (giant kernel),
* every giant step value, target * B^(m*i), of every target (giant kernel; a prime whose B has
  order below m does no giant steps, and each of its targets is added once instead),
* a hash of every verified proper factor (p, k, n, c) written to the factor file (host).

The baby and giant step values are fully reduced Montgomery residues, which are already spread
over [0, p), so they are added without a hash (2 instructions per step), which keeps the
checksum's cost in the giant kernel to a few percent.  A skipped, repeated or wrong value almost
always changes the sum, but a 64-bit sum is not a proof.

A sum does not depend on the order the GPU runs the work in, the segment size, the work-group size,
the number of compute units or checkpoint/resume, so two correct runs of the same input file, -p
and -P with the same program version give the same checksum on any GPU.  A run that skipped primes,
targets or steps, or computed a wrong power, almost always gives a different one.

Resuming keeps the checksum and the factor file in step.  Factor lines written after the last
checkpoint (the program stopped before writing it) are removed from the factor file on resume and
found again.  They are removed by cutting the file in place after the last checkpointed factor, so
the checkpointed lines are never rewritten and an interruption cannot lose them.  A resumed run that
finds the work unit already complete checks its factor file the same way, keeps a valid "no factors"
line and checksum line, and writes them if they are missing (or replaces a partly written one).

A checkpoint is only used by the same program version (CHECKPOINT_VERSION in cl_sieve.h, increased
whenever the checkpoint layout, the search or the checksum definition changes), for the same work
unit (base, p and n range, k list), the same input (a hash of every term, taken before resuming
removes the factored ones) and the same Q.  Otherwise it is reported and not used, and the work
unit starts again, so one result never mixes two inputs or two program versions.  Its position
must be in the p range and its factor count at most the number of terms.  On resume each factor
line (complete or not) is checked before its term is removed: it must be exactly "p | k*b^n+1" or
"p | k*b^n-1" with k and n below 2^31, the term must be a candidate of the input, p must be odd and
in the range searched before the checkpoint, and p must divide the term without being equal to it
(see Terms equal to a sieve modulus).

### Self test

`-s` runs the self test (selftest.cpp); no other arguments are needed.  It builds 17 input files
from fixed seeds, so every run tests the same files.  Tests 1 to 6, 11, 12, 14 and 15 are like the
project's files: long n ranges, the terms presieved with the primes 3 to 997 (so they have the
empty residue classes of a sieved file, and the model chooses Q > 1 as in real runs), then about
0.5% to 1% of the n kept.  Tests 7 to 10, 13, 16 and 17 are edge cases with small n ranges.  Tests 14
to 16 have many sequences: 150, 500 and 512 (MAX_SEQUENCES).

What the files cover besides the BSGS itself:

* p from 3 (tests 7, 8, 13, 16): the small primes below 800 (addsmallprimes), p dividing k, p dividing
  b (b = 5, and b = 2^31-2 = 2 * 3^2 * 7 * 11 * 31 * 151 * 331), and primes where b has a small
  order (the order-of-B path of the giant kernel).
* Test 1's range holds 1005833971, a base 2 strong pseudoprime with no factor below 800: the GPU
  generates and searches it like a prime (it also passes setupprime's b^(p-1) == 1 test for b = 2),
  and it is part of the checksum.
* The largest values: k = 1 and k = 2^31-1 (tests 7 and 9), n = 2^31-1 (test 9), b = 2^31-1 with p
  above b (test 12), p in the top 3e5 below 2^64 (test 11, the getsegprimes overflow guard), 512
  sequences (test 16).
* Large k with no quadratic character table (the Jacobi symbol in setupk): the planted k, up to 2^31,
  and in test 16 most of its 512 k (up to 10^7), once the tables' 16 MiB budget is used up.
* Terms equal to a sieve modulus, test 17, base 2, p from 1100 to 2310000: the prime
  terms 2^13-1, 2^16+1 and 2^17-1, which must be kept; 149331*2^3+1 = 1093^2, a base 2 strong
  pseudoprime that the GPU searches, whose only prime factor is below the range, so the term has no
  factor and is kept; and 288021*2^3-1 = 1103 * 2089, another such pseudoprime, which must be
  reported with 1103.  When 1103 and 2304167 are in one segment the host keeps 1103 and counts 2304167
  as an other factor (run A on a GPU with about 167 or more compute units: the range has 170017 primes
  and a segment about 1024 per compute unit); otherwise 1103 removes the term from the GPU's bitmap
  first (runs B to E, and run A on smaller GPUs).

A planted sequence has its k (below 2^31) chosen so that a prime of the range divides one of its
terms, so every range above 1e9 has factors to find.  For tests 2, 4, 12 and 15 the program finds them
at run time.  At 2^62 and the top of 2^64 only about 1 in 100 to 1 in 700 primes divides a term with
k < 2^31 in the n range, so those were found offline and are listed in selftest.cpp.  Test 10's window
(p above 2^63) is centred on 13835058055321709473, a prime found offline that divides 276366008*7^1338-1:
a term below 2^64 has no proper prime factor above 2^63, and a prime term is not a factor of itself.
Test 7 has ten prime terms in its range (3 = 1*2^2-1, 5 = 1*2^2+1, ...): each must be kept, not
reported (see Terms equal to a sieve modulus).

Each file's factors are found with a CPU reference sieve (its own Montgomery arithmetic and a
deterministic Miller-Rabin test, not the program's code): each remaining term's smallest prime
factor in the range.  For short n ranges it steps b^n through the range for every prime; for long
ones it runs a plain baby-step giant-step search over the whole range for every prime and k (no
residue classes or subsequences).  Each file is then sieved on the GPU five ways:

* A: Q chosen by the model, the largest BSGS local size, the normal segment size,
* B: the same Q with local size 64 and 3001 primes per segment,
* C: Q = 1, or Q = 60 if the model chose 1,
* D: Q = 720,
* E: resume.  A run of p up to mid (just below the middle reference factor, 1000 primes per
  segment); its final state is written with the program's write_state as the checkpoint a run of
  the whole range would leave at p = mid+1 (the checksum and the counts at a given p do not depend
  on the segments).  A factor line of a later prime and a partly written line are appended to the
  factor file, as if the program had stopped while writing them, and a run of the whole range
  resumes from the checkpoint at start-up.  It must find exactly the reference factors up to mid
  in the first run, remove both lines, and end with the factors and checksum of A and the checksum
  line (-checksum).  Both are normal runs: the program's main loop is the same as in any run.

Every run must report exactly the reference factors, A, B and E must give the same checksum, and
every run's checksum must equal the known value for that file and Q (the expected[] table in
selftest.cpp, from the CPU emulator; test 8 also from an RTX GPU run, with the same values;
tests 14 to 16 from the kernels run on a CPU OpenCL stand-in that also gives the values of tests 1 to
13; test 10's planted file and test 17 from a CPU OpenCL stand-in that reproduces the known values of
tests 7 to 9 and 13).  So a device that computes any prime, K'^E, baby step or giant step differently fails even
if it finds the same factors: it would not validate against other devices under BOINC.  The known
values must be regenerated whenever the test files, the BSGS plan, the Q model or the checksum
definition change; a failing run prints the checksums it got.  The table also holds the Q the model
must choose for each file: if run A gets another Q, the checksums cannot be verified and the self
test stops at once with an error.
The test prints a PASS/FAIL line per file and a summary, and exits with an error if any test
failed.  In a standalone run it writes and removes rssieve_selftest_input.txt (up to about 40MB),
rssieve_selftest_factors.txt and, for run E, rssieve_selftest_stateA.ckp and
rssieve_selftest_stateB.ckp in the working directory.  It uses separate checkpoint filenames from
a normal work unit (stateA.ckp, stateB.ckp).

### Smallest factor

Each term is reported with the smallest proper divisor found by the sieve in the requested range.
The sieve moduli are the primes below 800 and the base 2 strong probable primes above (getsegprimes),
which include a few composites (base 2 strong pseudoprimes, e.g. 341550071728321 = 10670053 * 32010157).
The residue-class tests may reject a composite modulus even when it divides a term (see Power residue
classes).  A composite divisor can be reported only if all its prime factors are below -p: any of its
prime factors in the range would be found first.  For an input already sieved for all primes below -p,
each reported factor is therefore the term's smallest prime factor in the range.

Within a segment the BSGS kernel only reads the candidate bitmap, so every prime of the segment
that divides a remaining term reports it.  The clearfactors kernel then removes those terms from
the bitmap before the next segment, and the host keeps the smallest verified proper divisor of
each term.  The larger divisors found in the same segment are counted as "other factors", together
with the moduli that divide k*b^n+c for an n that is not a remaining term (not in the input file,
or factored in an earlier segment).  The result does not depend on the order in which the GPU runs
the primes of a segment.  The other-factor count is a statistic, not part of the work checksum.

Because each term keeps its smallest reported factor, repeated successful runs of the same range
produce the same factor file.

### Terms equal to a sieve modulus

With small n a term k*b^n+c can be within the sieve range and equal to one of the sieve moduli.
The host checks for this (term_equals_p) at the start of verify_factor, before Montgomery modular
verification.  A modulus equal to the term is not a proper divisor and is not reported.

The sieve modulus may be prime or a base 2 strong pseudoprime (see Smallest factor).  The host does
not test it for primality, since neither case is a proper divisor of the term.  If a smaller proper
divisor was already found in the same segment, the host counts the modulus equal to the term as an
other factor and keeps the smaller divisor.  If a proper divisor was found in an earlier segment,
the term has already been removed from the GPU bitmap.  Otherwise the term remains unfactored by
this search, and the program prints "k*b^n+c = p not a factor".  No larger modulus can divide the
term, so removing it from the GPU bitmap changes no later factor result, and a resumed run gives
the same factors and checksum.

A composite term whose modulus is searched has all its prime factors below that modulus.  If one
is in the requested range, a smaller factor is found first.  Otherwise its prime factors are below
-p (for example, 2^41-1 = 13367 * 164511353 with -p above 164511353).  A factor file line whose p
equals its term is rejected on resume.  Self-test 17 covers both prime and pseudoprime terms.

## Running the program
```
Usage: rssieve -p <pmin> -P <pmax> -i <input file> [options]

  -p <pmin>   first prime to sieve, at least 3
  -P <pmax>   last prime to sieve, below 2^64 (the range [pmin, pmax] is inclusive)
  -i <file>   sr2sieve/sr5sieve ABCD input file, at most 512 sequences (each k*b^n+c at most once)
  -f <file>   factor file (default: psp_sr2sieve.out)
  -checksum   write the work checksum as the last line of the factor file
  -v          print the modelled cost of each subsequence modulus Q
  -s          run the self test (no other arguments needed)
  -h          print this help

Search limits (k*b^n+c):
  p           3 <= pmin <= p <= pmax < 2^64
  k           1 <= k < 2^31
  b           2 <= b < 2^31, not a perfect power, the same for every sequence
  n           1 <= n < 2^31
  c           +1 or -1

A missing or invalid value for -p, -P, -i or -f stops the program with an error.  An unknown
argument is reported with a warning and ignored (a BOINC client or app_info.xml can add its own,
such as --device N).  The input file, the factor file and the checkpoint files (stateA.ckp,
stateB.ckp) must be different files: a fresh run (one not resuming from a checkpoint) empties the
factor file, and checkpoints overwrite the checkpoint files.  Filenames must not contain spaces
or tabs, even when quoted on the command line, because the parser splits the reconstructed
command line on whitespace.

Use sr2sieve/sr5sieve, or another program that generates a compatible ABCD file, to create the
initial input file.

Program gets the OpenCL GPU device index from BOINC.  To run stand-alone, the program will
default to GPU 0 unless an init_data.xml is in the same directory with the format:

<app_init_data>
<gpu_type>NVIDIA</gpu_type>
<gpu_device_num>0</gpu_device_num>
</app_init_data>

or

<app_init_data>
<gpu_type>ATI</gpu_type>
<gpu_device_num>0</gpu_device_num>
</app_init_data>
```

## License

Copyright (C) 2026 Bryan Little

RSSieve is free software: you can redistribute it and/or modify it under the terms of the GNU
General Public License as published by the Free Software Foundation, either version 3 of the License,
or (at your option) any later version.

RSSieve is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the
implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
License in [COPYING](COPYING) for more details.

### Third-party software

These keep their own copyright and license:

| | Copyright | License |
|---|---|---|
| sr5sieve, which RSSieve is adapted from | Geoffrey Reynolds | GNU GPL, version 2 or any later version |
| BOINC libraries, linked into the program | University of California | GNU LGPL, version 3 or any later version ([text](licenses/LGPL-3.0.txt)) |
| cl.h, cl_platform.h, cl_version.h | The Khronos Group Inc. | Apache License 2.0 ([text](licenses/Apache-2.0.txt)) |
| cltoh.pl | Ken Brazier | Public domain |
