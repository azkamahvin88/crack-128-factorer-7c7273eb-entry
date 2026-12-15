# Study — Crack 128 Big Numbers: Fastest Python Factorer

Competition: `u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`
($2 pot, top 3 paid, free entry, closes 2026-12-19T01:00:00Z).
Metric: lowest CPU time (net of a null entry), python3.13, 1 CPU,
every hidden case under 0.75 s wall including interpreter start.
Probe runs under 20 clock ticks are re-timed amplified 100x, so both
startup and per-run work count, and output must be byte-identical on
every run (fully deterministic program, no unseeded randomness).

## Contract verified from the source

- `GET /api/competitions/<slug>/requirements` (no key): deliverable is
  `main.py` at repo root, run as `python3 -P -s main.py`, stdlib only,
  repo at most 1 MiB, LICENSE required, `.makefun/owner.json` claim
  file naming a wallet on the account.
- Competition rules text: the grader reads the single file
  `/input/<id>.in` and expects `/output/<id>.out`; stdin is closed and
  stdout is not read. The public sample instead pipes stdin to stdout,
  so `main.py` supports both: an `/input/*.in` file wins, otherwise it
  reads stdin and writes stdout. Output name mirrors the input id.
- Input: line 1 is N (1..128), then N integers X (2..2^62-1), LF
  terminated, duplicates allowed. Output: one line per X, prime
  factors non-decreasing, single spaces, multiplicity repeated.
- Hidden tests (rules, summarised): 12 tests, ~1000 numbers. Each test
  holds at most about 5 numbers with two prime factors above 2^28 and
  at most about 11 above 2^24; the reference program took 0.12-0.22 s
  on the graders' slower run. Mixes include small-prime-times-large,
  full-range uniform, mid-sized products (smaller factor 2^19..2^28,
  or 3-4 primes of 2^12..2^20), mostly primes up to 2^62 (2^61-1 and
  2^62-57 named), near-the-top numbers (2^62-1 = 3 x 715827883 x
  2147483647 named), strong pseudoprimes to random small base sets in
  every test plus published pseudoprimes/Carmichael numbers in most,
  prime powers (squares, cubes above 1000, p^2 q), small numbers,
  smooth numbers (2^61, 3^39 named), and uniform draws.

## Leaderboard / opponent study

When first found there were 0 entries; hours later 21 entries, all
`sourceWithheld=true`, dev standings unranked (placements held, cpu
n/a), so no opponent source or timing can be studied. Entry titles
reveal the field's approach, and it is uniform: "Kulin Brent
Factorer", "Pollard Rho", "Primorial Brent", "Primorial-GCD Brent
Factorer", "Batch-CRT Pollard-Brent", "Chunk-GCD Brent",
"primorial gcd + deterministic Miller-Rabin + batched Pollard-Brent",
"Primorial-gcd + deterministic Miller-Rabin + unrolled Pollard-Brent",
"Primorial Sieve, Seven Bases, Brent Rho", "Brent rho, exact 64-bit
Miller-Rabin", and similar. Baseline = primorial-gcd strip +
deterministic Miller-Rabin + batched Pollard-Brent. Winning therefore
comes from implementation detail in Python, not a different algorithm
family. No opponent source was read or copied; everything below was
written fresh and benchmarked locally (CPython 3.12 on this VM; the
grader pins 3.13, so absolute numbers will differ, relative ones are
what the choices rest on).

## Candidates considered and benchmarked

Local micro-benchmarks (process_time, shared VM, so treat as ±20%):

- Brent iteration on a 1e9 x 1e9 semiprime: ~0.55 us per q-accumulating
  step; standard Brent (half the steps skip the q product) averages
  ~0.31 us per function evaluation, ~46k evaluations for p ~ 1e9.
- Miller-Rabin `pow(a, d, n)`: ~12.3 us at 62 bits, ~7.3 us at 32
  bits, ~2.2 us at 20 bits. Seven bases on a 62-bit prime ~86 us.
- `math.isqrt`: ~0.13 us. Prime-square check before Miller-Rabin is
  nearly free and saves a hopeless rho on p^2.
- Batch-CRT rho (one rho sequence modulo the product of all remaining
  composites): measured iteration cost grows superlinearly with
  modulus size because CPython big-int multiply/divide is Karatsuba +
  schoolbook division: ~0.82 us/step at 62 bits, ~2.6 us at 310 bits
  (5 numbers), ~10.4 us at 992 bits (16), ~461 us at 7936 bits (128).
  Per-number Brent costs ~0.31 us/eval, so a 16-wide batch step
  (10.4 us) is already slower than 16 separate steps (~5 us), and a
  5-wide batch (2.6 us) loses to 5 separate (~1.6 us). Batch-CRT is a
  trap in CPython despite looking good on paper; rejected.
- Pollard rho Floyd: ~57k evaluations vs Brent's ~46k on the same
  p ~ 1e9 cases, and 3 evaluations per step; rejected.
- Brent snapshot variant (q accumulated on every step): fewer
  evaluations (~44k) but every step pays the q product, net slower
  (18.8 ms vs 14.2 ms per p ~ 1e9 case). Standard Brent kept.
- Brent batch size m: 128 beats 32 and 256 on hard semiprimes; m=32
  kept for n <= 2^40 where overshoot past the collision matters.
  Accumulating q without `% n` inside a batch was slower at every
  batch size (big-int growth beats the saved mod). Unrolling the
  inner loops by 4 was within noise; not kept, for readability.
- ECM / Pollard p-1 / SQUFOF: all need thousands of Python-level
  modular multiplications per number at these sizes; rho's expected
  ~1.25*sqrt(p) cheap steps win for p <= 2^31. Rejected.
- Trial division by a Python prime loop: thousands of Python
  iterations per number; replaced by gcd strip (below).

### Small-factor strip bound

One batch gcd replaces trial division: G = gcd(primorial_B, product
of all inputs) finds every prime <= B dividing any input, then
gcd(x, G) isolates each input's small factors (g is squarefree; its
prime factors are factored recursively and divided out with full
multiplicity). Measured batch-strip cost per 128-number test and
Brent evaluations saved on simulated log-uniform mixes (small x
large, mid products, full range, uniform):

| B      | strip cost / 4 tests | Brent evals | est. total |
|--------|----------------------|-------------|------------|
| 100    | 0.40 ms              | 1,110,088   | 344.5 ms   |
| 1,000  | 0.52 ms              | 1,108,210   | 344.1 ms   |
| 3,000  | 0.81 ms              | 1,104,884   | 343.3 ms   |
| 10,000 | 1.42 ms              | 1,085,098   | 337.8 ms   |
| 20,000 | 2.42 ms              | 1,067,704   | 333.4 ms   |
| 30,000 | 3.40 ms              | 1,059,516   | 331.8 ms   |
| 50,000 | 5.34 ms              | 1,052,380   | 331.6 ms   |
| 100,000| 9.91 ms              | 1,046,792   | 334.4 ms   |

The curve is flat between 20k and 50k; B = 20,000 chosen (primorial
is 28,574 bits / 7,144 hex chars, parsing it costs ~11 us, versus
~0.5-1 ms to sieve and multiply it out at startup; B = 1,000,000
would cost ~29 ms of gcd per test and a 360k-char literal). A
cofactor <= B^2 = 4x10^8 with no factor <= B is then prime for free,
which also covers most of the small-numbers test.

### Miller-Rabin bases

Exactness is not negotiable: every hidden test plants strong
pseudoprimes to random small base sets. Used published proven sets by
size (2 / 2,3 / 31,73 / 2,3,5 / 2,3,5,7 / 2,7,61 below 4.76x10^9;
first 5, 6, 7 primes below 1.15x10^12, 3.47x10^12, 3.42x10^14), then
Sinclair's seven bases {2, 325, 9375, 28178, 450775, 9780504,
1795265022}, exact for all n < 2^64. Base 2 runs first, so most
composites cost one pow; primes pay all bases. Baillie-PSW was
considered (exact below 2^64 by exhaustive verification) but its
Lucas sequence is a 62-step Python loop, no faster than the extra
C-level pow calls; rejected.

## Final design

1. Dedupe inputs (cache: duplicates factor once).
2. Batch primorial-gcd strip, B = 20,000; divide out small factors
   with multiplicity.
3. Cofactor <= 4x10^8 is prime; else isqrt square check, then
   deterministic Miller-Rabin, then verified cube-root check, then
   Pollard-Brent (c = 1, 2, ... deterministic fallback, backtracking
   when a batch gcd collapses to n, restart with next c if r exceeds
   2^23). Recursion on both halves.
4. Sort factors, join lines. Imports: os, sys, math only.

The primorial hex literal in main.py was generated once by a sieve +
product tree script (primes <= 20000, 2262 primes) and spliced into
the hand-written source; it is a constant, not code read at runtime.

## Verification

- Public sample via stdin: `2 2 2 3 3 5 / 999999937 /
  1000000007 1000000009` — exact.
- Grader mode: `/input/case1.in` produced `/output/case1.out` with
  the same bytes, stdin closed.
- Brute-force comparison for every x in 2..4999.
- Named/edge numbers: 561, 1105, 1729 (Carmichael), 2047, 3277, 4033
  (base-2 pseudoprimes), 3215031751 (SPSP to 2,3,5,7),
  3825123056546413051 (SPSP to the first nine prime bases; factored as
  149491 x 747451 x 34233211), 2^62-1 = 3 x 715827883 x 2147483647,
  2^62-2, 2^62-57 (prime), 2^61-1 (prime), 2^61, 3^39, 999999937^2,
  1000003^3, 2147483647^2, 2, 3, 4 — all correct, factors prime,
  product checks out, sorted.
- 300 randomly constructed products of primes (product of output
  factors equals input, every factor prime, sorted).
- 128 copies of the sample semiprime: one factoring, identical lines.

## End-to-end benchmark (local, median of 5, solve() only)

Simulated mixes shaped like the hidden tests (hard semiprimes capped
as the rules describe):

| mix                    | n   | median |
|------------------------|-----|--------|
| 5 hard semiprimes (2^28..2^31 factors) + 91 primes | 96 | 78 ms |
| mostly primes + 8 semiprimes | 128 | 49 ms |
| small x large (log-uniform)  | 68  | 33 ms |
| uniform 2..2^62-1            | 128 | 56 ms |
| mid-sized products           | 80  | 81 ms |
| prime powers                 | 64  | 4 ms  |
| smooth                       | 96  | 0.7 ms |
| small (<10^6)                | 128 | 1.8 ms |

Worst simulated case ~81 ms of work, far under the 0.75 s cap even
before noting the reference's 0.12-0.22 s per test on the graders.
Single-number run (largest prime below 2^62) end-to-end subprocess:
~34 ms wall including interpreter start on this VM.

## Revision (second build pass)

Three measured changes, plus an I/O fix from re-reading the kit:

- **Pollard p-1 stage before Brent** for composites n > 2^46:
  gcd(2^E - 1, n) with E = lcm(1..1000) (1438 bits, embedded hex).
  The earlier ECM/p-1 rejection assumed Python-level loops, but
  pow() does the exponentiation in C: ~0.23 ms per attempt. On 60
  hard semiprimes (factors 2^28..2^31, Brent ~12.4 ms each) it found
  a proper factor 8/60 times; on 60 mid semiprimes (smaller factor
  2^20..2^28) 10/60. Staged variants (500/1500/3000, 1000/3000,
  1000/4000) and single stages B = 300..1500 were benchmarked on
  hard/mid/small-x-large/triple-prime sets; single-stage B = 1000
  had the best total (832 ms vs 959 ms Brent-only across the four
  60-case sets), because later stages pay ~0.5 ms on every failure
  for only a few percent more successes. gcd = n or 1 falls through
  to Brent unchanged.
- **Trial division for the small-factor part**: factoring the
  squarefree g from the strip used to recurse through Miller-Rabin
  and Brent per distinct small prime. Now that subtree trial-divides
  by the primes <= 37 first (remainder < 37^2 is prime); a stripped
  cofactor has no factor <= 20000 and skips trial division entirely,
  so hard/prime mixes pay nothing. Smooth mix: 5.9 -> 1.1 ms.
- **Per-solve factor cache**: a square's root, a repeated
  small-factor part, or a shared cofactor is factored once per
  solve() call (cleared each call, so nothing carries between test
  cases). Prime-powers mix: 1.08 -> 0.86 ms.
- **I/O**: the kit's grade-local process driver hands the case
  directories over as MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR (the
  server sets them to /input and /output); main() now reads both
  variables with /input and /output as defaults, and picks the input
  file in sorted order for determinism. The stdin -> stdout sample
  fallback is unchanged.

Before/after on the simulated mixes above (median of 5 interleaved
runs, same inputs, outputs byte-identical), two independently seeded
mix sets: total 618.8 -> 555.4 ms (-10.2%) and 689.8 -> 638.3 ms
(-7.5%). Largest gains: smooth -81%, small -36%, prime powers -17
to -20%, mid/small-x-large/uniform/near-top -3 to -19%; the
mostly-primes mix was flat to slightly slower (the p-1 stage's
~0.2 ms is wasted on its few semiprimes when it finds nothing),
well inside the total gain.

Re-verified after the revision: brute force 2..4999, the named/edge
set above (Carmichael numbers, 3825123056546413051, 2^62-1, prime
squares/cubes), 259 randomly constructed products byte-identical to
the previous version, 128 duplicates, and all four kit public
examples (ex1-brief, ex2-edges, p1-practice, p2-full) byte-exact via
both stdin and MAKEFUN_INPUT_DIR/MAKEFUN_OUTPUT_DIR modes. The
embedded p-1 exponent was checked equal to lcm(1..1000) recomputed
from scratch.
