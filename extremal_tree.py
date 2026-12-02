"""All maximizers of the ratio q/DRSO for n-vertex trees, up to isomorphism.

python extremal_tree.py 121                # solve from scratch; output all edge lists
python extremal_tree.py --verify [n]       # certify a row or the entire sibling CSV
Standard library only. No table is consulted by the solver.
"""

import argparse
import csv
import json
import sys
from fractions import Fraction
from math import factorial, isqrt
from pathlib import Path


SCALE = 10**14
# Each slope is at most sqrt(2). Every potential is also checked edge by edge.
SLOPES = [SCALE * x // 10000 for x in
          (14142, 13900, 13000, 11500, 9000, 5000, 0, -5000, -10000, -20000, -40000)]


def parents(degrees):
    result = [-1]
    for i, degree in enumerate(degrees):
        result.extend([i] * (degree - (i != 0)))
    return result


def above_spectrum(degrees, threshold):
    """Exact test: threshold*I-Q is positive definite iff all pivots are positive."""
    parent = parents(degrees)
    pivots = [threshold - d for d in degrees]
    for i in range(len(degrees) - 1, -1, -1):
        if pivots[i] <= 0:
            return False
        if i:
            pivots[parent[i]] -= 1 / pivots[i]
    return True


def upper_certificate(degrees, scaled_threshold):
    """A True result proves q < scaled_threshold/SCALE. False requests more work."""
    parent = parents(degrees)
    pivots = [scaled_threshold - d * SCALE for d in degrees]
    for i in range(len(degrees) - 1, -1, -1):
        if pivots[i] <= 0:
            return False
        if i:
            pivots[parent[i]] -= (SCALE**2 + pivots[i] - 1) // pivots[i]
    return True


def lower_weights(n):
    weights = [[0] * n for _ in range(n)]
    for a in range(1, n):
        for b in range(1, a + 1):
            scaled = isqrt((a**4 + b**4) * SCALE**2) // (a * b)
            weights[a][b] = weights[b][a] = scaled
    return weights


def potentials(n, weights):
    result = []
    for slope in SLOPES:
        f = [0]
        for a in range(1, n):
            value = weights[a][1] - slope
            for b in range(2, a):
                value = min(value, weights[a][b] - slope + (b - 1) * f[b])
            f.append(value)
        # This inequality alone justifies the bound, even for unbalanced trees.
        if any(f[a] > weights[a][b] - slope + (b - 1) * f[b]
               for a in range(1, n) for b in range(1, n)):
            # Zero is always admissible: floor(SCALE*w) >= floor(SCALE*sqrt(2)).
            f = [0] * n
        result.append(f)
    return result


def search(n, cutoff, inspect):
    """Visit every positive-excess partition, or certify its entire prefix below cutoff."""
    weights = lower_weights(n)
    functions = potentials(n, weights)
    prefix_count = 0

    def visit(degrees, parent, excess, cost, pending):
        nonlocal prefix_count
        prefix_count += 1
        size = len(degrees)
        if excess == 0:
            complete = degrees + [1] * (n - size)
            total = cost + sum(weights[complete[parent[i]]][1] for i in range(size, n))
            inspect(complete, total)
            return

        lower = cost + max(slope * (n-size) + val for slope, val in zip(SLOPES, pending))
        cap = degrees[-1] - 1
        repeats, left = divmod(excess, cap)
        envelope = degrees + [cap+1] * repeats + ([left+1] if left else [])
        envelope.extend([1] * (n-len(envelope)))
        cut = cutoff()
        if upper_certificate(envelope, lower * cut.numerator // cut.denominator):
            return

        parent_degree = degrees[parent[size]]
        for child in range(min(cap+1, excess+1), 1, -1):
            next_pending = [v - f[parent_degree] + (child-1)*f[child]
                            for v, f in zip(pending, functions)]
            visit(degrees + [child], parent + [size] * (child-1),
                  excess-child+1, cost+weights[parent_degree][child], next_pending)

    for k in range(2, n):
        visit([k], [-1]+[0]*k, n-k-1, 0, [k*f[k] for f in functions])
    return prefix_count


def verify(row):
    n = int(row["n"])
    winner = []
    for block in row["degree_counts"].split():
        degree, count = map(int, block.split("^"))
        winner.extend([degree] * count)
    if (len(winner) != n or min(winner) < 1 or sum(winner) != 2*(n-1)
            or winner != sorted(winner, reverse=True)):
        raise ValueError("invalid degree sequence")
    cut = Fraction(int(row["cut_numerator"]), int(row["cut_denominator"]))
    survivor_count = 0

    def inspect(complete, total):
        nonlocal survivor_count
        if complete == winner:
            if above_spectrum(complete, cut * Fraction(total+n, SCALE)):
                raise ArithmeticError("nominee failed to clear the cutoff")
            survivor_count += 1
        elif not above_spectrum(complete, cut * Fraction(total, SCALE)):
            raise ArithmeticError(f"challenger not excluded: {complete}")

    prefix_count = search(n, lambda: cut, inspect)
    if survivor_count != 1:
        raise ArithmeticError(f"expected one certified winner, got {survivor_count}")
    return prefix_count


class Candidate:
    def __init__(self, degrees):
        self.degrees = degrees
        self.q_lo = Fraction(degrees[0])
        self.q_hi = Fraction(2*degrees[0]+1)
        self.counts = {}
        for child, parent in enumerate(parents(degrees)[1:], 1):
            pair = degrees[parent], degrees[child]
            self.counts[pair] = self.counts.get(pair, 0) + 1
        self.bounds = {}

    def interval(self, bits):
        if bits in self.bounds:
            return self.bounds[bits]
        unit = 1 << bits
        while (self.q_hi - self.q_lo) * unit > 1:
            mid = (self.q_lo + self.q_hi) / 2
            if above_spectrum(self.degrees, mid):
                self.q_hi = mid
            else:
                self.q_lo = mid
        sum_lo = sum(count * (isqrt((a**4+b**4)*unit**2) // (a*b))
                     for (a,b), count in self.counts.items())
        sum_hi = sum_lo + len(self.degrees)-1
        result = self.q_lo*unit/sum_hi, self.q_hi*unit/sum_lo
        self.bounds[bits] = result
        return result


def compare(a, b):
    if a.degrees == b.degrees:
        return 0
    n = len(a.degrees)
    bits = 26
    gap_bits = None
    while True:
        al, ah = a.interval(bits)
        bl, bh = b.interval(bits)
        if al > bh:
            return 1
        if ah < bl:
            return -1
        # A nonzero score difference is >= 2**(-gap_bits):
        # L*(qa*Wb-qb*Wa) is an algebraic integer, L=((n-1)!)^2.
        # Its field has degree <= n^2 * 2^(number of distinct radicands),
        # and every conjugate has size <= 4*L*n^3. Use the integer norm.
        if gap_bits is None:
            L = factorial(n-1)**2
            radicals = {u**4+v**4 for u,v in a.counts.keys() | b.counts.keys()}
            degree = n*n*(1 << len(radicals))
            gap_bits = (degree-1)*(4*L*n**3).bit_length() + (L*n**4).bit_length()
        if bits >= gap_bits:
            width = max(ah-bl, bh-al)
            if (width.numerator << gap_bits) < width.denominator:
                return 0
        bits *= 2


def solve(n):
    # One admissible initial tree. Pruning never assumes that this shape wins.
    k = min(n-1, max(2, isqrt(4*n)))
    branches = min(k, (n-k-1)//2) if k >= 3 else 0
    chain = n-k-1-2*branches
    seed = [k] + [3]*branches + [2]*chain
    seed.extend([1]*(n-len(seed)))
    best = [Candidate(seed)]
    lower = best[0].interval(26)[0]

    def inspect(degrees, total):
        nonlocal lower, best
        if upper_certificate(degrees, total*lower.numerator//lower.denominator):
            return
        if degrees == best[0].degrees:
            return
        challenger = Candidate(degrees)
        order = compare(challenger, best[0])
        if order > 0:
            best = [challenger]
            lower = max(lower, challenger.interval(26)[0])
        elif order == 0:
            best.append(challenger)

    visited = search(n, lambda: lower, inspect)
    result = []
    for candidate in best:
        lo, hi = candidate.interval(44)
        result.append({"degrees": candidate.degrees,
                       "edges_zero_based": [[p,i] for i,p in enumerate(parents(candidate.degrees)) if i],
                       "score_interval": [str(lo), str(hi)],
                       "score_approx": float((lo+hi)/2)})
    return {"n": n, "prefixes_checked": visited, "winners": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="?")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.n is not None and args.n < 3:
        parser.error("the paper's domain is n >= 3")
    if args.n is not None:
        sys.setrecursionlimit(max(sys.getrecursionlimit(), args.n+100))
    if not args.verify:
        if args.n is None:
            parser.error("supply n, or --verify for the table")
        print(json.dumps(solve(args.n)))
        return
    target = args.n
    with Path(__file__).with_name("certified_trees.csv").open(encoding="utf-8") as data:
        rows = [r for r in csv.DictReader(data) if target is None or int(r["n"]) == target]
    if not rows:
        raise SystemExit("order is outside the certificate table")
    for row in rows:
        print(f"n={row['n']}: unique winner {row['degree_counts']}; {verify(row)} prefixes")


if __name__ == "__main__":
    main()
