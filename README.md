# beal-search

Brute-force search for a counterexample to the Beal conjecture. Self-verifying,
vectorised, and — as expected — it finds nothing.

## The conjecture

> If `A^x + B^y = C^z` where `A, B, C, x, y, z` are positive integers and
> `x, y, z > 2`, then `A`, `B` and `C` share a common prime factor.

A counterexample is any solution with `gcd(A, B, C) == 1`. One is worth
[$1,000,000](https://www.ams.org/profession/prizes-awards/ams-supported/beal-prize),
held in trust by the American Mathematical Society.

You will not find one with this. The conjecture has survived searches orders of
magnitude beyond anything here. What a run *does* produce is the list of
solutions that do exist — every one a shared-factor construction in disguise,
which is a decent illustration of why the conjecture looks true.

## Use

No install. NumPy is optional: present, it runs a vectorised path ~25x faster;
absent, it falls back to the pure-stdlib one. Both produce byte-identical output.

```
$ python3 beal.py
3^3 + 6^3 = 3^5    gcd=3
7^3 + 7^4 = 14^3   gcd=7
3^6 + 18^3 = 3^8   gcd=3
26^3 + 26^4 = 78^3 gcd=26
...

bases <= 3000, exponents 3..40, sums <= 1e+11
130 solutions, 0 counterexamples, 0.0s (search_fast)
```

```
--max-base N   largest A and B to try        (default 3000)
--max-exp N    largest x and y to try        (default 40)
--limit N      largest A^x + B^y considered  (default 1e11, accepts 1e13)
--self-check   run the assertions and exit
```

`C` and `z` are deliberately *not* bounded by `--max-base` / `--max-exp`. They
fall out of the sum, and capping them would discard real solutions such as
`1647^4 + 19764^3 = 24705^3`, whose `C` exceeds both bases.

## How it stays small

Two facts do most of the work, so the code doesn't have to.

**`gcd(A, B, C) == 1` if and only if `gcd(A, B) == 1`.** Any prime dividing both
`A` and `B` divides `A^x + B^y = C^z`, and therefore divides `C`. The three-way
test collapses to a two-way one, and nothing anywhere needs to factor an integer.

**One representation per value is enough.** If `v == C1^z1 == C2^z2`, then `C1`
and `C2` are powers of a common root, so they have identical prime factors.
Since `gcd(...) == 1` depends only on *which* primes appear, keeping a single
representation cannot hide a counterexample. Both `terms()` and `power_table()`
keep the smallest base — equivalently the largest exponent — so `2^9` and `8^3`
collapse to one entry and the output is one row per numeric equation rather than
one per way of writing it.

Together those turn the search into: build a dict of `C^z -> (C, z)`, build a
sorted list of `A^x` terms, and run one upper-triangular pass that breaks as soon
as the sum exceeds the limit. No integer nth-root extraction, no float rounding,
no precision games.

**A modular sieve does the rejecting.** Profiling the scalar version showed 43
million dictionary lookups and essentially nothing else — the pair loop *is* the
program. `search_fast()` vectorises it: every `C^z` marks its residue mod 2^20,
and a sum landing on an unmarked residue cannot be a perfect power, so it is
discarded with one array lookup instead of a hash probe. Sound by construction —
a real hit is in the table, so its residue is marked — and false positives are
harmless, since `searchsorted` rejects them. That is worth ~25x, after which the
loop is memory-bandwidth bound rather than interpreter bound.

## The self-check

A search that finds nothing proves only that it is broken. `self_check()` runs
before *every* search — it costs 0.1 ms — and asserts that the machinery
recovers `3^3 + 6^3 = 3^5` and `7^3 + 7^4 = 14^3`, that every solution in range
has `gcd > 1`, and that row count equals distinct-equation count.

It also runs `search_fast()` and `search()` against each other and requires
byte-identical output, at three limits chosen by mutation testing rather than at
random: `16`, where a solution lands exactly on the limit; `2000000`, where the
sieve first admits false positives and a sum above the largest known power must
not index off the end of the array; and `1e10` for bulk agreement. A wide random
range misses all three.

Break any of those and the script aborts before doing a single pass.

## Scaling

| `--max-base` | `--limit` | solutions | stdlib | vectorised |
|---|---|---|---|---|
| 3,000 | 1e11 | 130 | 0.5s | 0.04s |
| 20,000 | 1.6e13 | 301 | 20s | 0.8s |
| 100,000 | 1e15 | 596 | not run | 29s |

Still quadratic in the number of bases — the sieve buys a constant factor, not a
better exponent, so ~25x in time is only ~5x in reachable bases. Going further
means leaving Python, and even then the published search bounds are far ahead.


## Also here: magic square of squares

`src/bin/magic.rs` searches for a 3x3 magic square of nine distinct perfect
squares — open since LaBar (1984), popularised by Gardner (1996), and the only
order still unsettled since Rome–Yamagishi handled every `n >= 4` in 2024.

### The reduction

A 3x3 magic square has magic sum `S = 3e` for centre `e`, and every pair
through the centre sums to `2e`. If all nine entries are squares then `e = m²`
and each pair satisfies `p² + q² = 2m²`. Substituting `s = (p+q)/2`,
`t = (p−q)/2` gives

```
s² + t² = m²
```

so **every pair is a Pythagorean triple with hypotenuse m**, with `p = s+t` and
`q = s−t`. A solution needs `m` to be the hypotenuse of at least four triples.
That is necessary but *not* sufficient: `m = 65 = 5·13` is the smallest with
four, and it admits no valid arrangement at all — its eight pair values split
into four small and four large with a gap, so every combination either
duplicates the centre or drives an entry negative.

Choosing the centre and two entries forces the rest:

```
b = 3e − a − c      d = e − a + c
i = 2e − a    h = 2e − b    g = 2e − c    f = 2e − d
```

A solution exists exactly when `b` and `d` both land back on squares, so the
search is exhaustive over `m` rather than heuristic. Triples are generated by
Euclid's formula and grouped by hypotenuse CSR-style; qualifying centres are
then checked in parallel.

### Results

| hypotenuse bound | centres with >= 4 triples | solutions | best | time | peak RSS |
|---|---|---|---|---|---|
| 1e6 | 254,549 | 0 | 6/9 | 0.4s | — |
| 1e7 | 2,924,760 | 0 | 6/9 | 7s | 0.3 GB |
| 1e8 | 32,420,174 | 0 | 6/9 | 112s | 2.5 GB |
| 2e8 | 66,554,331 | 0 | 6/9 | 260s | 5.1 GB |

Best near-miss, at `m = 845` (multiples such as `m = 4225 = 5·845` are the same
square scaled by `k²`):

```
  455²    1426681     713²
1015369     845²     412681
  959²       37²     1105²
```

Six squares. `b = 1426681` is not square while its partner `h = 37²` is — they
are independent, because `b` is forced rather than drawn from a pair, which is
why counts of 6 and 8 are reachable at all.

Two caveats. This parameterisation requires both diagonals to be fully square,
so it cannot reach near-misses that place non-squares elsewhere — for the
9-square target it is complete, for near-miss records it is not. And 2e8 is
nowhere near published coverage; memory is the binding constraint, at roughly
`8n` bytes of index plus the triples.
