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
