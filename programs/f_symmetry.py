"""Exact symmetry checks for F in the paper, Section 4.2 (Proposition 4.1).

Python standard library only; adapted from examples_ranks.py. Exhaust all
5040 column permutations: Stab(F) = AGL(1,7), order 42, and its intersection
with Aut(P), for the cyclic Fano plane P, is H, order 21. Also check that
AGL(1,7) normalizes H and that its unweighted evaluation sum gives 0 on F.
The uniqueness calculation of Section 4.2 / Problem 7.1 is in three_rows.py.
Usage: python3 f_symmetry.py
"""
from collections import Counter
from itertools import combinations, permutations
import time


SEEDS = (
    ((0,), (1, 2, 3), (4, 5, 6)),
    ((0,), (1, 2, 4), (3, 5, 6)),
    ((0,), (1, 3, 4), (2, 5, 6)),
    ((0,), (2, 3, 4), (1, 5, 6)),
    ((0, 1), (2, 3), (4, 5, 6)),
    ((0, 1), (2, 4), (3, 5, 6)),
    ((0, 1), (2, 5), (3, 4, 6)),
)
H = tuple(tuple((a * i + b) % 7 for i in range(7))
          for a in (1, 2, 4) for b in range(7))
WITNESSES = ((1, 2, 4, 5, 4, 2, 5), (1, 2, 4, 7, 3, 5, 4), (1, 2, 4, 7, 6, 3, 5))


def permute_mask(mask, perm):
    return sum(1 << perm[i] for i in range(7) if mask >> i & 1)


def f_orbits():
    """The seven distinct-monomial orbits, encoded as triples of row masks."""
    return [{p for h in H for p in permutations(
        tuple(sum(1 << h[i] for i in block) for block in seed))}
        for seed in SEEDS]


def evaluate(poly, columns):
    rows = tuple(sum(1 << i for i, c in enumerate(columns) if c >> r & 1) for r in range(3))
    return sum(all(a & b == a for a, b in zip(mon, rows)) for mon in poly) % 2


def group_sum(poly, group):
    total = 0
    for perm in group:
        for columns in WITNESSES:
            moved = [0] * 7
            for i, value in enumerate(columns):
                moved[perm[i]] = value
            total ^= evaluate(poly, moved)
    return total


def main():
    start, passed = time.monotonic(), True

    def check(cond, message):
        nonlocal passed
        passed &= bool(cond)
        print(("ok   " if cond else "FAIL ") + message + f"  [{time.monotonic() - start:.0f}s]", flush=True)

    orbits = f_orbits()
    poly = set()
    for orbit in orbits:
        poly.symmetric_difference_update(orbit)
    check(sum(map(len, orbits)) == len(poly) == 798,
          "Proposition 4.1: seven disjoint monomial orbits define F, total 798")
    ordered = sorted(poly)
    fano = {sum(1 << ((i + b) % 7) for i in (0, 1, 3)) for b in range(7)}
    pairs = Counter(pair for line in fano
                    for pair in combinations([i for i in range(7) if line >> i & 1], 2))
    stabilizer, autos = set(), set()
    for perm in permutations(range(7)):
        lookup = [permute_mask(mask, perm) for mask in range(128)]
        if all(tuple(lookup[a] for a in mon) in poly for mon in ordered):
            stabilizer.add(perm)
        if {lookup[line] for line in fano} == fano:
            autos.add(perm)
    affine = {tuple((a * i + b) % 7 for i in range(7)) for a in range(1, 7) for b in range(7)}
    check(len(affine) == 42 and stabilizer == affine,
          f"Section 4.2: all 5040 column permutations tested; Stab(F) = AGL(1,7), order {len(stabilizer)}")
    normalized = True
    for g in affine:
        inv = tuple(g.index(i) for i in range(7))
        normalized &= {tuple(g[h[inv[i]]] for i in range(7)) for h in H} == set(H)
    check(len(set(H)) == 21 and normalized,
          "Section 4.2: H has order 21 and is normalized by AGL(1,7)")
    check(len(pairs) == 21 and set(pairs.values()) == {1} and len(autos) == 168 and affine & autos == set(H),
          "Section 4.2: cyclic Fano lines are translates of {0,1,3}; "
          "|Aut(P)| = 168; AGL(1,7) intersect Aut(P) = H (order 21)")
    values = [evaluate(poly, frame) for frame in WITNESSES]
    check(values == [0, 0, 1] and group_sum(poly, H) == 1 and group_sum(poly, affine) == 0,
          "Section 4.2: F(X1), F(X2), F(X3) = 0, 0, 1; L_H(F) = 1; L_AGL(F) = 0")
    print("f_symmetry: " + ("ALL CHECKS PASSED" if passed else "SOME CHECKS FAILED"), flush=True)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
