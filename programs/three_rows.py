"""Three rows: the defect F, the lift Q and the blocks b_{3,3,s} (Section 4 of the paper).

Statements checked (including construction checks for the computed results):
 Proposition 4.1: F has 798 monomials, each using every column once, of degree <= 3 in each row; it is invariant
   under the row permutations and under x -> x + y; there are 1855 products of at most three atoms whose supports cover
   [7]; F(V1), F(V2), F(V3) = 0, 0, 1; L(F) = 1 and L vanishes on the 1855 products; a_{3,3,7} = 309, b_{3,3,7} = 308.
 After it: b_{3,3,s} = 1, 1, 2, 6, 24, 104, 254, 308, 182, 42 for s = 0..9, with a_{3,3,s} = b_{3,3,s} except at s = 7;
   hence rk A_{n-3,3}(n) = 1395, 5370, 17663, 50818, 130979 for n = 6..10 (the values n = 7, 8 are compared with the
   incidence matrices in incidence_ranks.py).
 Proposition 4.5: Q has degree <= 3 in each row (and it is GL(4,2)-invariant of exact support
   8); L(R_i Q_j) = delta_ij.
 Section 7: F is, up to a scalar, the only H-invariant GL(3,2)-invariant of degree <= 3 in each row whose monomials use
   each column once (such invariants: dimension 15; H-fixed ones: dimension 1).
Encoding here: a monomial in e rows and k columns is an integer with bit r*k + i for the variable in row r, column i;
a frame is encoded in the same way, and a monomial is 1 on a frame iff its bits are contained in the frame's bits.
Usage: python3 three_rows.py
"""
import itertools
from math import comb
import numpy as np
from common import check, finish, atom_block, invariant_block, rank_ints, span
from f_symmetry import H, WITNESSES, f_orbits

K = 7


def pmul(A, B):
    out = set()
    for a in A:
        for b in B:
            out ^= {a | b}
    return out


def rowmask(m, r, k):
    return (m >> (r * k)) & ((1 << k) - 1)


def support(m, e, k):
    s = 0
    for r in range(e):
        s |= rowmask(m, r, k)
    return s


def row_degree(P, e, k):
    return max(bin(rowmask(m, r, k)).count("1") for m in P for r in range(e))


def swap_rows(P, r1, r2, e, k):
    out = set()
    for m in P:
        masks = [rowmask(m, r, k) for r in range(e)]
        masks[r1], masks[r2] = masks[r2], masks[r1]
        out ^= {sum(x << (r * k) for r, x in enumerate(masks))}
    return out


def transvect(P, e, k):
    """the substitution x_{0,i} -> x_{0,i} + x_{1,i}"""
    out = set()
    for m in P:
        masks = [rowmask(m, r, k) for r in range(e)]
        b = masks[0]
        sub = b
        while True:
            nm = list(masks)
            nm[0] = b & ~sub
            nm[1] |= sub
            out ^= {sum(x << (r * k) for r, x in enumerate(nm))}
            if sub == 0:
                break
            sub = (sub - 1) & b
    return out


def invariant(P, e, k):
    """invariance under the row transpositions and one transvection, which generate GL(e,2)"""
    return all(swap_rows(P, r, r + 1, e, k) == P for r in range(e - 1)) and transvect(P, e, k) == P


def frame(cols, e, k):
    """frame with the given column values (bit r of a column value = row r) in the monomial encoding"""
    return sum(((v >> r) & 1) << (r * k + i) for i, v in enumerate(cols) for r in range(e))


def evaluate(Parr, X):
    """values of the polynomial (uint64 array of monomials) at the frames X (uint64 array)"""
    return (np.count_nonzero((Parr[None, :] & ~X[:, None]) == 0, axis=1) & 1).astype(np.uint8)


# ------------------------------------------------------------------ F
orbits = f_orbits()
F = set()
for orbit in orbits:
    F ^= {sum(mask << (r * K) for r, mask in enumerate(mon)) for mon in orbit}
check(sum(map(len, orbits)) == len(F) and
      {tuple(sorted(bin(rowmask(m, r, K)).count("1") for r in range(3))) for m in F} == {(1, 3, 3), (2, 2, 3)},
      f"Section 4.2: seven disjoint orbit sums, sizes {[len(o) for o in orbits]}; row-degree profiles (1,3,3), (2,2,3)")
check(len(F) == 798 and all(support(m, 3, K) == 127 and bin(m).count("1") == 7 for m in F) and row_degree(F, 3, K) <= 3,
      "F: 798 monomials, each with exactly one variable of every column, degree <= 3 in each row")
check(invariant(F, 3, K), "F is invariant under the row permutations and x -> x + y (these generate GL(3,2))")

# ------------------------------------------------------------------ the functional L
# atoms as functions: alpha_S = [the columns in S are independent] (|S| <= 3), checked on all frames of |S| columns
ok = True
for size in (1, 2, 3):
    S = tuple(range(size))
    h = {0}
    for r in range(3):
        h = pmul(h, {0} | {1 << (r * size + i) for i in S})
    alpha = np.array(sorted(m for m in h if support(m, 3, size) == (1 << size) - 1), dtype=np.uint64)
    cols = list(itertools.product(range(8), repeat=size))
    X = np.array([frame(c, 3, size) for c in cols], dtype=np.uint64)
    ok &= np.array_equal(evaluate(alpha, X), np.array([len(span(c)) == 1 << size for c in cols], dtype=np.uint8))
check(ok, "the atom alpha_S (support part of h_{l_S}) is the indicator that the columns in S are independent, |S| <= 3")

supports = [S for size in (1, 2, 3) for S in itertools.combinations(range(K), size)]
prods = []


def rec(start, chosen, cover):
    if cover == 127 and chosen:
        prods.append(tuple(chosen))
    if len(chosen) == 3:
        return
    for j in range(start, len(supports)):
        rec(j + 1, chosen + [supports[j]], cover | sum(1 << i for i in supports[j]))
rec(0, [], 0)
check(len(prods) == 1855, f"{len(prods)} products of at most three atoms whose supports cover [7]")

V = WITNESSES
Farr = np.array(sorted(F), dtype=np.uint64)
fV = evaluate(Farr, np.array([frame(v, 3, K) for v in V], dtype=np.uint64))
check(list(fV) == [0, 0, 1] and len({v for v in V[2]}) == 7, "F(V1), F(V2), F(V3) = 0, 0, 1 (V3 lists the 7 Fano points)")
Vh = []
for v in V:
    for h in H:
        w = [0] * K
        for i in range(K):
            w[h[i]] = v[i]
        Vh.append(tuple(w))
LF = int(evaluate(Farr, np.array([frame(w, 3, K) for w in Vh], dtype=np.uint64)).sum() % 2)
Lprods = [sum(all(len(span([w[i] for i in S])) == 1 << len(S) for S in P) for w in Vh) % 2 for P in prods]
check(LF == 1 and not any(Lprods), "L(F) = 1, and L vanishes on all 1855 products: F is not in C^(3,3)")

# ------------------------------------------------------------------ the blocks
b = [atom_block(3, 3, s) for s in range(10)]
a = [invariant_block(3, 3, s) for s in range(10)]
check(b == [1, 1, 2, 6, 24, 104, 254, 308, 182, 42], f"b_(3,3,s), s = 0..9: {b} (ranks on the orbits of column tuples)")
check(a == [x + (s == 7) for s, x in enumerate(b)], f"a_(3,3,s), s = 0..9: {a}; a = b except a_(3,3,7) = 309")
check(sum(a[s] * comb(7, s) for s in range(8)) == 5371,
      "Section 4.2: dim I^(3,3)_7 = 5371; support-7 quotient dimension a-b = 1")
ranks = [sum(b[s] * comb(n, s) for s in range(10)) for n in range(6, 11)]
check(ranks == [1395, 5370, 17663, 50818, 130979] and
      ranks == [sum(a[s] * comb(n, s) for s in range(10)) - comb(n, 7) for n in range(6, 11)],
      f"rk A_(n-3,3)(n) = sum_s b_(3,3,s) C(n,s) = dim I - C(n,7) for n = 6..10: {ranks}")

# ------------------------------------------------------------------ the lift Q (4 rows, 8 columns, u in column 7)
Q = set()
for u in range(1, 16):
    p = (u & -u).bit_length() - 1                  # lowest row where u is 1; the other rows coordinatize F^4/<u>
    rows = [r for r in range(4) if r != p]
    sub = set()
    for m in F:
        terms = {0}
        for fr in range(3):
            for i in range(7):
                if m >> (fr * 7 + i) & 1:
                    opts = {1 << (rows[fr] * 8 + i)}
                    if u >> rows[fr] & 1:
                        opts.add(1 << (p * 8 + i))
                    terms = pmul(terms, opts)
        sub ^= terms
    ind = {0}                                      # the indicator that column 7 equals u
    for r in range(4):
        ind = pmul(ind, {1 << (r * 8 + 7)} if u >> r & 1 else {0, 1 << (r * 8 + 7)})
    Q ^= pmul(sub, ind)
check(row_degree(Q, 4, 8) <= 3 and all(support(m, 4, 8) == 255 for m in Q),
      "Proposition 4.5: Q has degree <= 3 in each row and exact support 8")
check(invariant(Q, 4, 8), "Proposition 4.5: Q is invariant under the row transpositions and a transvection, hence under GL(4,2)")
Qarr = np.array(sorted(Q), dtype=np.uint64)
mat = []
for i in range(8):                                 # R_i: column i := e_4, the other columns get the last row 0
    others = [c for c in range(8) if c != i]
    row = []
    for j in range(8):                             # Q_j: the column u in position j
        perm = [c for c in range(8) if c != j] + [j]
        frames = []
        for w in Vh:
            W = [0] * 8
            W[i] = 8
            for t, c in enumerate(others):
                W[c] = w[t]
            frames.append(frame([W[c] for c in perm], 4, 8))
        row.append(int(evaluate(Qarr, np.array(frames, dtype=np.uint64)).sum() % 2))
    mat.append(row)
check(mat == [[int(i == j) for j in range(8)] for i in range(8)], "Proposition 4.5: L(R_i Q_j) = delta_ij for i, j = 1..8")

# ------------------------------------------------------------------ uniqueness of F (Problem 7.1)
nat = list(itertools.product(range(3), repeat=K))          # natural monomials: a row ("colour") for each column
pos = {c: i for i, c in enumerate(nat)}
bounded = [c for c in nat if all(c.count(r) <= 3 for r in range(3))]


def tau(c):                                                # x_1 -> x_0 + x_1 on natural monomials
    ones = [i for i in range(K) if c[i] == 1]
    return [tuple(0 if (i in ones and sub[ones.index(i)]) else c[i] for i in range(K))
            for sub in itertools.product((0, 1), repeat=len(ones))]


def rowperm(c, s):
    return [tuple(s[x] for x in c)]


def colperm(c, h):
    w = [0] * K
    for i in range(K):
        w[h[i]] = c[i]
    return [tuple(w)]


gens_gl = [tau, lambda c: rowperm(c, (1, 0, 2)), lambda c: rowperm(c, (0, 2, 1))]
gens_h = [lambda c: colperm(c, [(i + 1) % K for i in range(K)]), lambda c: colperm(c, [(2 * i) % K for i in range(K)])]


def fixed_dim(gens):
    vecs = []
    for c in bounded:
        v = 0
        for t, g in enumerate(gens):
            img = 1 << pos[c]
            for x in g(c):
                img ^= 1 << pos[x]
            v |= img << (t * len(nat))
        vecs.append(v)
    return len(bounded) - rank_ints(vecs)


d_gl, d_glh = fixed_dim(gens_gl), fixed_dim(gens_gl + gens_h)
check(d_gl == 15 and d_glh == 1, f"Section 4.2 / Problem 7.1: natural GL(3,2)-invariants of row degree <= 3 on 7 columns: dimension {d_gl}; "
                                 f"H-invariant ones: dimension {d_glh} (spanned by F)")
finish("three_rows")
