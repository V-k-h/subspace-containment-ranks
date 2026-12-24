"""Other fields (Section 6 of the paper).

Statements checked:
 (1) q = 4, e = 1: the p-rank of points against hyperplanes of PG(n-1,4) is 1 + n^2 (Hamada), n = 2..5; so the blocks
     are b = (1, 1, 2): the block of a support of size 2 has dimension 2.
 (2) c = e = 2: dim C_n = q+3, 2(q^2+q+1), (q^2+1)(q^2+q+1) for n = 2, 3, 4 and q = 3, 4 (C_n is spanned by the
     functions [x, y in K] of pairs (x, y), K a subspace of codimension <= 2 of F_q^n; ranks over F_p).
 (3) n = 5, planes against lines of PG(4,q): p-rank 551 (q = 3) and 2226 (q = 4), so the left kernel has dimension 659
     and 3571; the left-kernel elements supported on the planes of a hyperplane span subspaces of dimension 654 and 3561.
     (q = 2 as a control: rank 76, and the local elements span the left kernel.)
 (4) Hence b(3) = (1, 1, 3, 13, 55, 110, ...) and b(4) = (1, 1, 4, 26, 224, 800, ...).
Usage: sage -python other_fields.py          (Sage 10; a few minutes)
"""
import itertools
from math import comb
import numpy as np
from common import check, finish, rank_ints
from sage.all import GF, VectorSpace, matrix


def field_ops(q):
    if q == 3:
        return (lambda a, b: (a + b) % 3), (lambda a, b: (a * b) % 3)
    exp, log = [1, 2, 3], {1: 0, 2: 1, 3: 2}                  # GF(4) = {0, 1, w, w^2} as 0, 1, 2, 3
    return (lambda a, b: a ^ b), (lambda a, b: 0 if a == 0 or b == 0 else exp[(log[a] + log[b]) % 3])


def rank_mod3(rows, ncols):
    M = np.array(rows, dtype=np.int64) % 3
    r = 0
    for col in range(ncols):
        nz = np.flatnonzero(M[r:, col])
        if not len(nz):
            continue
        p = r + nz[0]
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * M[r, col]) % 3
        for i in np.flatnonzero(M[:, col]):
            if i != r:
                M[i] = (M[i] - M[i, col] * M[r]) % 3
        r += 1
        if r == M.shape[0]:
            break
    return r


def dim_C(q, n):
    add, mul = field_ops(q)
    vecs = list(itertools.product(range(q), repeat=n))
    N = len(vecs)
    forms = [f for f in vecs if any(f)]

    def ev(f, v):
        t = 0
        for a, b in zip(f, v):
            t = add(t, mul(a, b))
        return t
    ker = {f: sum(1 << i for i, v in enumerate(vecs) if ev(f, v) == 0) for f in forms}
    subs = {(1 << N) - 1} | set(ker.values())
    for f, g in itertools.combinations(forms, 2):
        K = ker[f] & ker[g]
        if bin(K).count("1") == q ** (n - 2):
            subs.add(K)
    pts_of = lambda K: [i for i in range(N) if K >> i & 1]
    if q == 4:                                              # characteristic 2: rows as integers
        rows = []
        for K in subs:
            v = 0
            for x in pts_of(K):
                v |= K << (x * N)
            rows.append(v)
        return rank_ints(rows)
    rows = []
    for K in subs:
        row = np.zeros(N * N, dtype=np.int64)
        P = pts_of(K)
        for x in P:
            row[[x * N + y for y in P]] = 1
        rows.append(row)
    return rank_mod3(rows, N * N)


def base_field(q):
    return GF(q, "z") if q > 3 else GF(q)


# (1) points against hyperplanes of PG(n-1,4)
ok = True
for n in range(2, 6):
    V = VectorSpace(base_field(4), n)
    pts = [P.basis()[0] for P in V.subspaces(1)]
    hyps = list(V.subspaces(n - 1))
    A = matrix(GF(2), len(pts), len(hyps), [[1 if p in Hy else 0 for Hy in hyps] for p in pts])
    ok &= A.rank() == 1 + n * n == sum(b * comb(n, s) for s, b in enumerate((1, 1, 2)))
check(ok, "q = 4, e = 1: rank of points against hyperplanes of PG(n-1,4) is 1 + n^2 = 1 + n + 2 C(n,2), n = 2..5")

# (2) dim C_n for c = e = 2
dims = {}
for q in (3, 4):
    for n in range(5):
        dims[(q, n)] = dim_C(q, n)
check(all(dims[(q, n)] == {2: q + 3, 3: 2 * (q * q + q + 1), 4: (q * q + 1) * (q * q + q + 1)}[n]
          for q in (3, 4) for n in (2, 3, 4)), f"c = e = 2: dim C_n for n = 2, 3, 4: q = 3 {[dims[(3, n)] for n in (2, 3, 4)]}, "
                                              f"q = 4 {[dims[(4, n)] for n in (2, 3, 4)]}")

# (3) planes against lines of PG(4,q)
res = {}
for q, p in ((2, 2), (3, 3), (4, 2)):
    V = VectorSpace(base_field(q), 5)
    key = lambda W: tuple(W.basis_matrix().echelon_form().list())
    lines = list(V.subspaces(2))
    lid = {key(L): i for i, L in enumerate(lines)}
    planes = list(V.subspaces(3))
    pid = {key(Y): i for i, Y in enumerate(planes)}
    A = matrix(GF(p), len(planes), len(lines), sparse=False)
    for r, Y in enumerate(planes):
        for L in Y.subspaces(2):
            A[r, lid[key(L)]] = 1
    rk, rkT = A.rank(), A.transpose().rank()
    local = []
    for U in V.subspaces(4):
        Ps = [pid[key(Y)] for Y in U.subspaces(3)]
        Ls = sorted({lid[key(L)] for L in U.subspaces(2)})
        for v in A.matrix_from_rows_and_columns(Ps, Ls).left_kernel().basis():
            w = [0] * len(planes)
            for i, x in zip(Ps, v):
                w[i] = x
            local.append(w)
    Lm = matrix(GF(p), local)
    res[q] = (rk, len(planes) - rk, Lm.rank(), rk == rkT and (Lm * A).is_zero())
    print(f"   q = {q}: {len(planes)} planes x {len(lines)} lines, rank {rk}, left kernel {len(planes) - rk}, "
          f"span of the hyperplane-supported kernel elements {Lm.rank()}", flush=True)
check(res[2][:3] == (76, 79, 79) and res[2][3], "q = 2 (control): rank 76; the hyperplane-supported elements span the kernel")
check(res[3][:3] == (551, 659, 654) and res[3][3], "q = 3: rank 551, left kernel 659, hyperplane-supported span 654")
check(res[4][:3] == (2226, 3571, 3561) and res[4][3], "q = 4: rank 2226, left kernel 3571, hyperplane-supported span 3561")

# (4) the blocks b(q) from dim C_n, n <= 5
for q, want in ((3, (1, 1, 3, 13, 55, 110)), (4, (1, 1, 4, 26, 224, 800))):
    values = {**{n: dims[(q, n)] for n in range(5)}, 5: res[q][0]}
    b = []
    for n in range(6):
        b.append(values[n] - sum(b[s] * comb(n, s) for s in range(n)))
    check(tuple(b) == want, f"q = {q}: b_0..b_5 = {b}")
finish("other_fields")
