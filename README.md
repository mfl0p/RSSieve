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
| sequences | at most 100 (MAX_SEQUENCES in cl_sieve.h), each k with each c at most once |

## How it works

1. Search parameters are given on the command line, with an sr2sieve/sr5sieve style ABCD input file.
2. A segment of sieve primes is generated on the GPU, about 1024 primes per compute unit
3. Four setup kernels prepare the primes, in this order.  setupprime (one work-item per prime)
   computes the per-prime constants.  setupk (two (prime, k) pairs per work-item) applies the
   quadratic character test, packs the pairs that pass into a local list so the K'^E powmods run
   on full warps, then uses power residue classes to restrict each k to a single residue class
   n == h (mod d) or eliminate it, splits that class into the subsequences that still have terms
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
one, so the GPU always has the next segments waiting and never sits idle between launches.

Segments are queued in batches:

* With the first segment of a batch the host also queues a non-blocking read of the GPU counters
  (primes in the segment, the largest prime count, the factor count), with an event.
* When the batch holds queue_target segments, the host waits on that event, that is until the
  batch's first segment has finished, so about queue_target-1 segments are still queued while it
  waits.  The wait polls the event every millisecond and sleeps in between, so a GPU run costs
  almost no CPU time.
* queue_target starts at 2 and then adapts to the GPU: the time between the ends of two batches'
  first segments, divided by the segments the GPU ran in between, is the time per segment, and
  queue_target is set to about 0.1 second of segments (at least 2, at most 1000).  A fast GPU gets
  long batches and few waits, a slow one short batches, and the queue never holds much more than
  about 0.1 second of work.

The counters read with the event also guard the factor array: factors found since the last
checkpoint stay on the GPU, and when more than half of the array is used a checkpoint is made at
once.  The other half covers the factors of the about 0.1 second of segments still queued.

A checkpoint is made every minute, or when the factor array is half full.  The host waits for the
batch, then drains the queue (a marker command and a wait for it), reads the factors and the
checksum from the GPU, writes them to the factor file and the checkpoint file, and queues
clearresult to reset the GPU counters.  The batch timing then starts again, since the queue was
empty.  At the end of the range the queue is drained the same way for the last results.

The status line and BOINC's fraction done are updated every 2 seconds from the host's p, the end
of the last segment queued, which is at most about 0.1 second of GPU work ahead of the GPU.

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
searched themselves, and every reported factor is verified on the CPU.  And subsequences that start above 
NMAX are not searched (d can exceed the n range). Before the powmod z = K'^E, setupk checks the quadratic
character (K'/p), read from a per k table indexed by p mod 4|s| (s is the squarefree part of K', K' with
its square factors removed; (K'/p) = (s/p) depends only on p mod 4|s|, so the host builds a table of it
for each k. A k whose table would be larger than 2 MB, |s| above about 8.4 million, has no table, and
setupk computes the Jacobi symbol (k/p) instead.).  K'*b^n == 1 needs (K'/p)*(b/p)^n == 1, so the k is
dropped if b is a quadratic residue and K' is not, or if (K'/p) fixes the parity of n and that parity has no
remaining terms.  On base 5 inputs with one parity per k this skips about half of the powmods.
The subsequence check below removes the classes that have no remaining terms in the input file.

### Subsequences

The input file usually has terms in only some residue classes of n.  Each k is split into
subsequences n == r (mod Q), with Q a divisor of 720, and only subsequences that still have terms
are searched.  For a prime with power residue class
modulus d the BSGS runs in base B = b^D, D = lcm(d, Q): a k in class n == h (mod d) becomes one BSGS
target for each of the D/d subsequences n == h + j*d (mod D) whose class mod gcd(D,720) still has
terms.  All targets of a prime share one baby step table, and each target only covers L/D values of n.

Q is chosen at start-up (subseq.cpp): the setup kernels' residue class logic runs on the CPU for
1000 primes from -p, and the Q with the lowest modelled GPU time is used.  Q = 1 is the plain
residue class method.  The model uses only integer arithmetic and the fixed BSGS plan (PLAN_LS,
PLAN_MAXM), not the device, so Q depends only on the input file, -p and the program version:
every computer running a work unit uses the same Q.  On a 78 sequence base 5 file (n = 7M to 25M)
at p = 8.06e16, Q = 60 has about 0.42 of the modelled GPU time per prime of Q = 1.  Use -v to print
the model for every Q.

### Baby/giant step balance

The number of baby steps m and giant steps M is chosen per prime (setuprecord) from the number of
BSGS targets S and the range L/D, minimising the parallel run time of a 256 work-item work-group
(PLAN_LS in subseq.h) with at most 4096 baby steps (PLAN_MAXM).  This plan is the same on every
device, whatever work-group size the giant kernel actually runs with, so every device computes the
same baby and giant steps (see Checksum).  Giant steps are spread over the
work-group as (target, giant step) pairs: the S*M pairs are cut into LS equal contiguous chunks,
one per work-item, so a work-item does at most ceil(S*M/LS) giant steps for any S (a chunk that reaches
the end of a target continues with the next one).  The hash table uses buckets of
four 16-bit fingerprints in local memory (one 8-byte read per lookup in the common case) with the
16-bit baby step index in global memory.  The table has 2048 buckets (16KB) and is kept at most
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
* a hash of every verified factor (p, k, n, c) (host).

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
in the range searched before the checkpoint, and p must divide the term.

### Self test

`-s` runs the self test (selftest.cpp); no other arguments are needed.  It builds 13 input files
from fixed seeds, so every run tests the same files.  Tests 1 to 6, 11 and 12 are like the
project's files: long n ranges, the terms presieved with the primes 3 to 997 (so they have the
empty residue classes of a sieved file, and the model chooses Q > 1 as in real runs), then about
0.5% to 1% of the n kept.  Tests 7 to 10 and 13 are edge cases with small n ranges.

What the files cover besides the BSGS itself:

* p from 3 (tests 7, 8, 13): the small primes below 800 (addsmallprimes), p dividing k, p dividing
  b (b = 5, and b = 2^31-2 = 2 * 3^2 * 7 * 11 * 31 * 151 * 331), and primes where b has a small
  order (the order-of-B path of the giant kernel).
* Test 1's range holds 1005833971, a base 2 strong pseudoprime with no factor below 800: the GPU
  generates and searches it like a prime (it also passes setupprime's b^(p-1) == 1 test for b = 2),
  and it is part of the checksum.
* The largest values: k = 1 and k = 2^31-1 (tests 7 and 9), n = 2^31-1 (test 9), b = 2^31-1 with p
  above b (test 12), p in the top 3e5 below 2^64 (test 11, the getsegprimes overflow guard).
* Large k with no quadratic character table (the Jacobi symbol in setupk): the planted k, up to 2^31.

A planted sequence has its k (below 2^31) chosen so that a prime of the range divides one of its
terms, so every range above 1e9 has factors to find.  For tests 2, 4 and 12 the program finds them
at run time.  At 2^62 and the top of 2^64 only about 1 in 100 to 1 in 700 primes divides a term with
k < 2^31 in the n range, so those were found offline and are listed in selftest.cpp.  Test 10's window
is centred on a prime factor of a term k*b^n+c below 2^64 (small n, kept in the file), found by
factoring the term.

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
selftest.cpp, from the CPU emulator; tests 8 and 10 also from an RTX GPU run, with the same
values).  So a device that computes any prime, K'^E, baby step or giant step differently fails even
if it finds the same factors: it would not validate against other devices under BOINC.  The known
values must be regenerated whenever the test files, the BSGS plan, the Q model or the checksum
definition change; a failing run prints the checksums it got.  The table also holds the Q the model
must choose for each file: if run A gets another Q, the checksums cannot be verified and the self
test stops at once with an error.
The test prints a PASS/FAIL line per file and a summary, and exits with an error if any test
failed.  It writes and removes rssieve_selftest_input.txt (up to about 40MB),
rssieve_selftest_factors.txt and, for run E, rssieve_selftest_stateA.ckp and
rssieve_selftest_stateB.ckp in the working directory.  It never touches a work unit's checkpoint
files (stateA.ckp, stateB.ckp).

### Smallest factor

Each term is reported with the smallest sieve modulus in the range that divides it.  The sieve moduli
are the primes below 800 and the base 2 strong probable primes above (getsegprimes), which include a
few composites (base 2 strong pseudoprimes, e.g. 341550071728321 = 10670053 * 32010157).  A
composite one can only divide a term that also has its smaller prime factors, so it can be reported
only for a term with a prime factor below -p: never for an input sieved to -p, and then each
reported factor is the term's smallest prime factor in the range.  Within a segment the BSGS kernel only
reads the candidate bitmap, so every prime of the segment that divides a remaining term reports it.  The
clearfactors kernel then removes those terms from the bitmap before the next segment, and the host keeps
the smallest verified factor of each term.  The larger ones are counted as "other factors", together
with the primes that divide k*b^n+c for an n that is not a remaining term (not in the input file, or
factored in an earlier segment).  The result does not depend on the order in which the GPU runs the
primes of a segment.

Because each term keeps its smallest reported factor, repeated runs of the same range produce the same factor
file.

## Running the program
```
Usage: rssieve -p <pmin> -P <pmax> -i <input file> [options]

  -p <pmin>   first prime to sieve, at least 3
  -P <pmax>   last prime to sieve, below 2^64 (the range [pmin, pmax] is inclusive)
  -i <file>   sr2sieve/sr5sieve ABCD input file, at most 100 sequences (each k*b^n+c at most once)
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
such as --device N).

Note that you will need to use sr2sieve/sr5sieve to generate the initial ABCD input file.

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


