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

The GPU keeps one bit per n of the input's n range for every sequence: 512 sequences over a 25M n
range need about 1.6 GB, which must fit in one GPU allocation.

## How it works

The primes are sieved in segments of about 1024 primes per GPU compute unit.  Each segment goes
through these steps, all on the GPU:

1. **Generate the primes.**  getsegprimes finds the segment's primes (base 2 strong probable
   primes), and addsmallprimes adds those below 800.
2. **Set up each prime.**  Four setup kernels prepare the search.  setupprime computes each prime's
   constants.  setupk uses the quadratic character and power residue classes to limit each k to
   one residue class of n, or to drop it.  setuprecord chooses each prime's number of baby and
   giant steps.  setuptargets writes the search targets: one for each subsequence of n (mod Q) that
   has terms in the input.  Q is chosen at start-up from the input file (-v prints the model).
3. **Search.**  The giant kernel runs a Baby-Step Giant-Step search for each prime, with its hash
   table in local memory.  Persistent work-groups take primes from a queue on the GPU.
4. **Remove factored terms.**  clearfactors removes the terms factored in the segment from the
   GPU's list of remaining terms, so later segments skip them.

The host queues segments about 0.1 second ahead of the GPU, and sleeps on an OpenCL marker while it
waits, so a run uses almost no CPU time.

About once a minute, and at the end, the host reads the results and writes a checkpoint.  It
verifies every factor on the CPU and writes each term's smallest factor to the factor file.  Where
factors are dense, the results are read more often, so that the GPU's factor array does not fill
up.  If it overflows anyway, the sieve goes back to the segment that overflowed and repeats it,
and the result is the same.

The sieve primes are base 2 strong probable primes, so a few are composite.  For an input already
sieved below -p, each reported factor is the term's smallest prime factor in the range.  A term
that equals a sieve prime is not reported.

## Checksum

Under BOINC two computers run each work unit, and the validator compares their results.  The
checksum shows that the whole sieve was done: it is a 64-bit sum of hashes of every prime searched,
every K'^E power, every baby step and giant step value, and every factor.  It does not depend on
the GPU, the segment size or checkpoints, so two correct runs of the same work unit give the same
checksum.  It is printed at the end of a standalone run, and with -checksum it is also the last
line of the factor file.

## Checkpoints

The program writes a checkpoint (stateA.ckp, stateB.ckp) about once a minute.  On resume it checks
the factor file, removes any lines written after the last checkpoint, and finds them again.  A
checkpoint from another program version or input is not used, and the work unit starts again.

## Self test

`-s` runs the self test.  It builds 17 input files, from project-like files to edge cases (p from 3
and near 2^64, the largest k, b and n, 512 sequences, prime and pseudoprime terms), and sieves each
one several ways: with different Q, work-group and segment sizes, resumed from a checkpoint, and
with a small factor array that overflows.  Every run must find the same factors as a CPU reference
sieve and give the known checksum.  The known checksums (selftest.cpp) must be regenerated when the
test files, the search plan, the Q model or the checksum change.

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

Unknown arguments are ignored with a warning (BOINC can add its own, such as --device N).  The
input, factor and checkpoint files must be different files, and filenames must not contain spaces.
A fresh run empties the factor file.

Use sr2sieve/sr5sieve, or another program that writes a compatible ABCD file, to create the input
file.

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

Copyright (C) 2027 Bryan Little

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
