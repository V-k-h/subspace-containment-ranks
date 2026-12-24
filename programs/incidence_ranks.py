"""2-ranks of incidence matrices quoted in the paper (Sections 3 and 4).

Statements checked:
 (1) rk A_{4,2}(7) = rk A_{5,3}(7) = 1009 (Section 3, against McClurg's table, which gives 505), as predicted by
     Corollary 3.12; both orientations, and our own elimination as a second implementation.
     Also rk A_{d,2}(n) = sum_s b_{2,n-d,s} C(n,s) with the blocks of Theorem B, for all 2 <= d <= n <= 7 (n <= 8 with
     --full): Theorem B and Theorem A(a) against the incidence matrices themselves.
 (2) rk A_{4,3}(7) = 5370 and rk A_{5,3}(8) = 17663 (Section 4: the values n = 7, 8 of sum_s b_{3,3,s} C(n,s)).
A_{d,e}(n) has rows indexed by the d-subspaces and columns by the e-subspaces of F_2^n. Ranks by M4RI (Sage) with the
matrix oriented with at least as many rows as columns, and on the transpose where it is small.
Usage: sage -python incidence_ranks.py [--full]       (see README.md for measured times and memory)
"""
import sys
from math import comb
from common import check, finish, subspaces, gauss, rank_ints, atom_block, b2
from sage.all import matrix, GF

FULL = "--full" in sys.argv


def basis_of(S):
    basis = []
    for v in sorted(S):
        if v and v not in _span(basis):
            basis.append(v)
    return basis


def _span(b):
    out = {0}
    for v in b:
        out |= {x ^ v for x in out}
    return out


def incidence_entries(n, d, e):
    """(number of d-spaces, number of e-spaces, list of (row, column) of the ones)"""
    Zs = subspaces(n, e)
    zid = {Z: i for i, Z in enumerate(Zs)}
    coeffs = [sorted(S - {0}) for S in subspaces(d, e)]
    ent = []
    for r, Y in enumerate(subspaces(n, d)):
        b = basis_of(Y)
        for cs in coeffs:
            Z = {0}
            for c in cs:
                v = 0
                for i in range(d):
                    if c >> i & 1:
                        v ^= b[i]
                Z.add(v)
            ent.append((r, zid[frozenset(Z)]))
    return gauss(n, d), len(Zs), ent


def m4ri_rank(n, d, e, transpose_too=False):
    nY, nZ, ent = incidence_entries(n, d, e)
    tall = nY >= nZ
    M = matrix(GF(2), nY if tall else nZ, nZ if tall else nY, sparse=False)
    for r, z in ent:
        if tall:
            M[r, z] = 1
        else:
            M[z, r] = 1
    rk = M.rank()
    rkT = M.transpose().rank() if transpose_too else rk
    own = None
    if nY * nZ <= 4 * 10 ** 7:                      # our own elimination as a second implementation
        rows = [0] * nZ
        for r, z in ent:
            rows[z] |= 1 << r
        own = rank_ints(rows)
    return rk, rkT, own, nY, nZ


def agree(r):
    return r[0] == r[1] and (r[2] is None or r[2] == r[0])


r1 = m4ri_rank(7, 4, 2, True)
r2 = m4ri_rank(7, 5, 3, True)
check(agree(r1) and agree(r2) and r1[2] is not None and r1[0] == r2[0] == 1009,
      f"rk A_(4,2)(7) = {r1[0]} ({r1[3]} x {r1[4]}), rk A_(5,3)(7) = {r2[0]} (both orientations, two implementations)")
ok, NMAX = True, 8 if FULL else 7
for n in range(2, NMAX + 1):
    for d in range(2, n + 1):
        r = m4ri_rank(n, d, 2)
        ok &= agree(r) and r[0] == sum(b2(n - d, s) * comb(n, s) for s in range(n + 1))
check(ok, f"rk A_(d,2)(n) = sum_s b_(2,n-d,s) C(n,s) (Theorem B) for all 2 <= d <= n <= {NMAX}")
b33 = [atom_block(3, 3, s) for s in range(10)]
r3 = m4ri_rank(7, 4, 3, True)
check(agree(r3) and r3[0] == 5370 == sum(b * comb(7, s) for s, b in enumerate(b33)),
      f"rk A_(4,3)(7) = {r3[0]} = sum_s b_(3,3,s) C(7,s)")
r4 = m4ri_rank(8, 5, 3, True)
check(agree(r4) and r4[0] == 17663 == sum(b * comb(8, s) for s, b in enumerate(b33)),
      f"rk A_(5,3)(8) = {r4[0]} ({r4[3]} x {r4[4]}, both orientations) = sum_s b_(3,3,s) C(8,s)")
finish("incidence_ranks")
