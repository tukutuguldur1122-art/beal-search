#!/usr/bin/env python3
"""Brute-force search for a counterexample to the Beal conjecture.

Beal: if A^x + B^y = C^z with A, B, C positive integers and x, y, z > 2,
then A, B and C share a prime factor.

A counterexample is a solution with gcd(A, B, C) == 1. Finding one is
worth $1,000,000 and is not going to happen here -- the conjecture has
survived searches far past anything this script reaches. What a run does
show is that the machinery works, by turning up the known gcd > 1
solutions (3^3 + 6^3 = 3^5, 7^3 + 7^4 = 14^3, ...).
"""

import argparse
import os
import sys
import time
from math import gcd


def power_table(limit):
    """value -> (C, z) for every C**z <= limit with C >= 2, z >= 3.

    One representation per value is enough: if v == C1**z1 == C2**z2 then
    C1 and C2 are powers of a common root, so they have the same prime
    factors -- and that is all gcd(A, B, C) depends on.
    """
    table = {}
    c = 2
    while c ** 3 <= limit:
        v, z = c ** 3, 3
        while v <= limit:
            table.setdefault(v, (c, z))
            v *= c
            z += 1
        c += 1
    return table


def terms(max_base, max_exp, limit):
    """Sorted (value, base, exp) for base**exp <= limit, 3 <= exp <= max_exp.

    One entry per value, keeping the smallest base -- equivalently the
    largest exponent. 2^9 and 8^3 are the same number, and since
    gcd(A, B, C) == 1 is invariant under re-rooting, a dropped
    representation cannot hide a counterexample. Deduping here rather
    than in the output also shrinks the pair loop, and matches the
    smallest-base convention power_table() already uses for C.
    """
    best = {}
    for b in range(1, max_base + 1):
        v, e = b ** 3, 3
        while v <= limit and e <= max_exp:
            best.setdefault(v, (b, e))  # b ascends, so the first win is smallest
            if b == 1:
                break  # 1**x is the same value for every x
            v *= b
            e += 1
    return sorted((v, b, e) for v, (b, e) in best.items())

def search(max_base, max_exp, limit):
    """Yield (A, x, B, y, C, z, g) for each A^x + B^y = C^z with A^x <= B^y.

    g is gcd(A, B, C); g == 1 is a counterexample. Note gcd(A, B, C) == 1
    exactly when gcd(A, B) == 1: any prime dividing A and B divides
    A^x + B^y = C^z and hence C.

    Only A, B, x, y are bounded by max_base and max_exp. C and z fall out
    of the sum and are bounded by limit alone. That asymmetry is required,
    not an oversight: capping C at max_base would discard real solutions
    such as 1647^4 + 19764^3 = 24705^3, whose C exceeds both bases.
    """
    table = power_table(limit)
    ts = terms(max_base, max_exp, limit)
    n = len(ts)
    for i in range(n):
        ax, A, x = ts[i]
        if 2 * ax > limit:
            break  # ts is sorted and B^y >= A^x, so no later pair fits either
        for j in range(i, n):
            by, B, y = ts[j]
            s = ax + by
            if s > limit:
                break
            hit = table.get(s)
            if hit is not None:
                C, z = hit
                yield A, x, B, y, C, z, gcd(gcd(A, B), C)


SIEVE = 1 << 20  # power of two so the modulus is a bitwise AND


def search_fast(max_base, max_exp, limit):
    """Vectorised twin of search(): identical yields, in identical order.

    A modular sieve does the rejecting. Every C^z in the table marks its
    residue mod SIEVE, so a sum landing on an unmarked residue cannot be a
    perfect power and is dropped without a lookup. Sound by construction:
    a real hit is in the table, so its residue is marked. False positives
    are fine -- searchsorted rejects them.
    """
    import numpy as np

    table = power_table(limit)
    ts = terms(max_base, max_exp, limit)
    vals = np.fromiter((v for v, _, _ in ts), dtype=np.int64, count=len(ts))
    meta = [(b, e) for _, b, e in ts]
    pk = np.fromiter(sorted(table), dtype=np.int64, count=len(table))
    ok = np.zeros(SIEVE, dtype=bool)
    ok[pk & (SIEVE - 1)] = True
    assert ok[pk & (SIEVE - 1)].all(), "sieve fails to mark a real power"
    last = len(pk) - 1

    for i in range(len(vals)):
        ax = int(vals[i])
        if 2 * ax > limit:
            break
        rest = vals[i:]
        hi = int(np.searchsorted(rest, limit - ax, side="right"))
        if not hi:
            continue
        sums = rest[:hi] + ax
        keep = np.nonzero(ok[sums & (SIEVE - 1)])[0]
        if not len(keep):
            continue
        cand = sums[keep]
        idx = np.searchsorted(pk, cand)
        np.minimum(idx, last, out=idx)
        A, x = meta[i]
        for k in keep[pk[idx] == cand]:
            B, y = meta[i + int(k)]
            C, z = table[int(sums[k])]
            yield A, x, B, y, C, z, gcd(gcd(A, B), C)


def pick_search(limit):
    """search_fast when numpy is importable and sums stay inside int64."""
    if limit < 1 << 62:  # sums reach 2 * limit
        try:
            import numpy  # noqa: F401
            return search_fast
        except ImportError:
            pass
    return search


def bound(s):
    """Parse a --limit: exact for plain integers of any size, 1e13 still works."""
    try:
        v = int(s)
    except ValueError:
        try:
            v = int(float(s))  # OverflowError on 1e309, which float()s to inf
        except (ValueError, OverflowError):
            raise argparse.ArgumentTypeError(f"not a usable limit: {s!r}")
    if v < 8:
        # 2^3 is the smallest C^z there is, so below 8 the search is empty
        raise argparse.ArgumentTypeError(f"limit must be at least 8, got {v}")
    return v


def self_check():
    """Verify the machinery against known solutions. Returns the count."""
    hits = list(search(max_base=10, max_exp=9, limit=10 ** 6))
    assert hits, "search found nothing at all -- machinery is broken"
    # uniqueness first: the assertions below read hits directly rather than a
    # dict keyed on (A, x, B, y), which would quietly swallow a duplicate row
    assert len({(A ** x, B ** y) for A, x, B, y, *_ in hits}) == len(hits), \
        "duplicate representations leaked into the output"
    assert all(g > 1 for *_, g in hits), "counterexample in the check range?!"
    fast = pick_search(10 ** 7)
    if fast is not search:
        # Boundaries located by mutation testing; a wide random range misses
        # all three. 16: a solution landing exactly on the limit. 2000000:
        # past SIEVE the filter admits false positives, and a sum above the
        # largest power must not index off the end. 1e10: bulk agreement.
        for mb, me, lim in ((60, 10, 16), (300, 12, 2_000_000), (900, 20, 10 ** 10)):
            assert list(fast(mb, me, lim)) == list(search(mb, me, lim)), \
                f"search_fast disagrees with search at limit={lim}"
    found = {(A, x, B, y): g for A, x, B, y, C, z, g in hits}
    assert found.get((3, 3, 6, 3)) == 3, found   # 27 + 216 = 243 = 3^5
    assert found.get((7, 3, 7, 4)) == 7, found   # 343 + 2401 = 2744 = 14^3
    return len(hits)

def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--max-base", type=int, default=3000,
                   help="largest A and B to try (default 3000)")
    p.add_argument("--max-exp", type=int, default=40,
                   help="largest x and y to try (default 40)")
    p.add_argument("--limit", type=bound, default=10 ** 11,
                   help="largest A^x + B^y considered (default 1e11)")
    p.add_argument("--self-check", action="store_true")
    a = p.parse_args()

    n = self_check()  # 0.1 ms, so every run re-verifies the machinery first
    if a.self_check:
        print(f"self-check ok: {n} solutions, all gcd > 1, one row per equation")
        return

    t0 = time.time()
    total = counterexamples = 0
    runner = pick_search(a.limit)
    for A, x, B, y, C, z, g in runner(a.max_base, a.max_exp, a.limit):
        total += 1
        tag = "COUNTEREXAMPLE" if g == 1 else f"gcd={g}"
        if g == 1:
            counterexamples += 1
        print(f"{A}^{x} + {B}^{y} = {C}^{z}   {tag}")

    print(f"\nbases <= {a.max_base}, exponents 3..{a.max_exp}, sums <= {a.limit:.3g}")
    print("one row per numeric equation; bases are the smallest representation "
          "(largest exponent) and gcd is that representation's")
    print(f"{total} solutions, {counterexamples} counterexamples, "
          f"{time.time() - t0:.1f}s ({runner.__name__})")


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        # piped into head/less and the reader went away; not an error here
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        sys.exit(0)
