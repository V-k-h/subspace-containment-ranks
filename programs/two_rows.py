"""Two rows: Theorem B, the lemmas of Section 3 on small cases, Table 1 and the corollaries (Sections 1 and 3).

Statements checked:
 (1) Theorem B against direct computations of the blocks: a_{2,c,s} from its definition for all c < s <= 10 (s <= 11
     with --full) (as
     functions on the partitions of [s] into at most three blocks, whose ANF has degree <= c in the row x; the row y
     then follows by the symmetry x <-> y), and b_{2,c,s} from the products of atoms for s <= 8.
 (2) The lemmas of Section 3 on small cases:
     Lemma 3.2: the polynomials H_{M,J}, with the stated coefficients, are invariant and independent, and their
       number theta_m is the dimension of the natural invariants, m <= 11;
     Lemmas 3.1 and 3.3: v(m,k) = dim N^(k)_M computed from the definition equals theta_m - dim E_{k-2}(J_m)
       and the formula of Theorem B, m <= 11; the expansion of r_Y and the dimension of Q_r, m <= 8;
     the bracket matching: mu_{h,p} words of weight w with p matched pairs, h <= 14;
     Lemma 3.1: splitting dimensions from generator constraints, s <= 5;
     Lemma 3.4: determinant +-1, h <= 9; Lemma 3.5: layer dimensions and quotient bases, h <= 8;
     Proposition 3.6: dim E_r for all residues, h <= 12;
     Lemma 3.7: the flat sums are the products, lie in N^(k), are independent and v(m,k) in number, m <= 12;
     Remark 3.9: nabla_i z_i = zbar_i zbar_j and nabla_i zbar_i = z_i z_j on the 16 values.
 (3) Table 1 (c <= 8) from Theorem B, and the values quoted after it; Corollary 1.1; Corollary 3.10
     (k <= 20, m < 80); Corollary 3.11 (s < 80); Corollary 3.12 (5 <= n < 80, and the values n = 5..14);
     the identities of Remark 3.13 (n < 40); Corollary 1.2(b): rho_n, n = 3..60.
The direct check of the incidence matrices themselves, rk A_{d,2}(n) for n <= 7, is in incidence_ranks.py.
Usage: python3 two_rows.py [--full]       (about 20 seconds; --full adds a few minutes; needs a C compiler, see README)
"""
import itertools
import sys
import numpy as np
from common import (check, finish, binom, orbits2, theta, v_formula, b2, gauss, rank_ints,
                    atom_block, invariant_block, gf2_rank)

FULL = "--full" in sys.argv
pc = lambda x: bin(x).count("1")


def popcounts(m):
    return np.array([pc(i) for i in range(1 << m)], dtype=np.int64)


# ------------------------------------------------------------------ (1) direct blocks
def invariant_blocks(s, seed=1):
    """[a_{2,c,s} for c = 0..s-1], from the definition. A function of exact support [s] is a function f of the
    colourings chi in {a,b,c}^s (a = (1,0), b = (0,1), c = (1,1)); it is invariant iff it is constant on the
    S_3-orbits. The ANF coefficient of the monomial w in {x, y, xy}^s is the sum of f over the colourings with chi_i =
    a where w_i = x, chi_i = b where w_i = y, and any chi_i where w_i = xy. We impose that the coefficients with
    x-degree #{i : w_i in {x, xy}} > c vanish, through 64*(floor(o_s/64)+2) random combinations (each
    combination is computed by the transposed transform, column by column)."""
    N = 3 ** s
    digits = (np.arange(N, dtype=np.int64)[:, None] // 3 ** np.arange(s)) % 3
    pw = 3 ** np.arange(s, dtype=np.int64)
    canon = np.min([(np.array(p)[digits] * pw).sum(axis=1) for p in itertools.permutations(range(3))], axis=0)
    _, orb = np.unique(canon, return_inverse=True)
    norb = int(orb.max()) + 1
    assert norb == orbits2(s)
    order = np.argsort(orb, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(orb[order]) != 0])
    xdeg = (digits != 1).sum(axis=1)                     # digit 0 = x, 1 = y, 2 = xy
    rng = np.random.default_rng(seed)
    nb = norb // 64 + 2
    out = []
    for c in range(s):
        mask = (xdeg > c).astype(np.uint64) * np.uint64(0xFFFFFFFFFFFFFFFF)
        cols = np.zeros((norb, nb), dtype=np.uint64)
        for t in range(nb):
            r = rng.integers(0, np.iinfo(np.uint64).max, size=N, dtype=np.uint64, endpoint=True) & mask
            for i in range(s):                           # (r_x, r_y, r_xy) -> (a: r_x + r_xy, b: r_y + r_xy, c: r_xy)
                v = r.reshape(-1, 3, 3 ** i)
                v[:, 0, :] ^= v[:, 2, :]
                v[:, 1, :] ^= v[:, 2, :]
            cols[:, t] = np.bitwise_xor.reduceat(r[order], starts)
        out.append(norb - gf2_rank(cols)[1])
    return out


SMAX = 11 if FULL else 10
ok = True
for s in range(1, SMAX + 1):
    ok &= invariant_blocks(s) == [b2(c, s) for c in range(s)]
check(ok, f"a_(2,c,s) from sampled degree conditions = Theorem B, all 0 <= c < s <= {SMAX} (seed 1)")
ok = all(atom_block(c, 2, s) == b2(c, s) for s in range(1, 9) for c in range(s))
check(ok, "b_(2,c,s) from the products of at most c atoms = Theorem B, all 0 <= c < s <= 8")


# ------------------------------------------------------------------ (2) the lemmas
# natural polynomials in the columns [m]: the monomial x_{[m]-Y} y_Y is bit Y of an integer
def natural_images(m):
    """for each Y: the images of x_{[m]-Y} y_Y under tau: x -> x + y and rho: (x, y) -> (y, x + y)"""
    full = (1 << m) - 1
    tau, rho = [], []
    for Y in range(1 << m):
        t, Z = 0, full ^ Y                               # the x-columns become x or y
        sub = Z
        while True:
            t ^= 1 << (Y | sub)
            if sub == 0:
                break
            sub = (sub - 1) & Z
        r, sub = 0, Y                                    # x-columns become y; y-columns become x or y
        while True:
            r ^= 1 << ((full ^ Y) | sub)
            if sub == 0:
                break
            sub = (sub - 1) & Y
        tau.append(t)
        rho.append(r)
    return tau, rho


def apply(images, P):
    out, Y = 0, 0
    while P:
        if P & 1:
            out ^= images[Y]
        P >>= 1
        Y += 1
    return out


def H(m, B, A):
    """H_{B,A} as a natural polynomial in the columns of B (a subset of [m]): coefficient of x_{B-Y} y_Y is
    Tr(w^(2|Y| - |Y & A|)), i.e. 1 iff 2|Y| - |Y & A| is not divisible by 3; as a vector over the subsets Y of B"""
    return {Y: (2 * pc(Y) - pc(Y & A)) % 3 != 0 for Y in range(1 << m) if Y & ~B == 0}


ok_basis, ok_v = True, True
for m in range(1, 12):
    tau, rho = natural_images(m)
    N = 1 << m
    J_m = [J for J in range(1 << (m - 1)) if (pc(J) - 2 * m) % 3 == 0]
    full = N - 1
    Hs = [sum(1 << Y for Y, x in H(m, full, J).items() if x) for J in J_m]
    img = [(tau[Y] ^ (1 << Y)) | ((rho[Y] ^ (1 << Y)) << N) for Y in range(N)]     # (tau + 1, rho + 1) of x_{M-Y} y_Y
    inv_dim = N - rank_ints(img)
    ok_basis &= (len(J_m) == theta(m) == inv_dim == rank_ints(Hs)
                 and all(apply(tau, h) == h and apply(rho, h) == h and not (h & 1) and not (h >> full & 1) for h in Hs))
    for k in range(1, m // 2 + 1):
        window = [Y for Y in range(N) if k <= pc(Y) <= m - k]
        v_def = len(window) - rank_ints([img[Y] for Y in window])
        E = rank_ints([sum(1 << t for t, J in enumerate(J_m) if J & A == A)
                       for d in range(k - 1) for At in itertools.combinations(range(m - 1), d)
                       for A in [sum(1 << i for i in At)]])
        ok_v &= v_def == theta(m) - E == v_formula(m, k)
check(ok_basis, "Lemma 3.2: the H_(M,J) are invariant, independent, without x_M and y_M, and span the natural "
                "invariants (dimension theta_m), m <= 11")
check(ok_v, "Lemmas 3.1 and 3.3: dim N^(k)_M from the definition = theta_m - dim E_(k-2)(J_m) = v(m,k) of Theorem B, "
            "m <= 11, all k")
check(all(invariant_block(c, 2, s) == sum(binom(s, m) * v_formula(m, s - c)
          for m in range(2 * (s - c), s + 1)) for s in range(1, 6) for c in range(s)),
      "Lemma 3.1: splitting dimensions agree with all row-generator constraints, 0 <= c < s <= 5")

TR = {0: 0, 1: 1, 2: 1}                                   # Tr(w^e) = 0 iff 3 | e
ok = True
for m in range(2, 9):
    for Y in range(1 << m):
        for u in range(1 << m):                           # r_Y(u) = Tr(w^(2|Y|) prod_{i in Y} w^(-u_i))
            lhs = TR[(2 * pc(Y) - pc(Y & u)) % 3]
            rhs, A = 0, Y
            while True:
                if A & u == A:
                    rhs ^= TR[(2 * pc(Y) + pc(A)) % 3]
                if A == 0:
                    break
                A = (A - 1) & Y
            ok &= lhs == rhs
for m in range(2, 10):
    for r in range(m - 1):
        rows = []
        for d in range(1, r + 2):
            for Yt in itertools.combinations(range(m), d):
                Y = sum(1 << i for i in Yt)
                rows.append(sum(1 << u for u in range(1 << m) if (2 * pc(Y) - pc(Y & u)) % 3 != 0))
        ok &= rank_ints(rows) == sum(binom(m - 1, j) for j in range(r + 1))
check(ok, "Lemma 3.3: r_Y = sum_(A <= Y) Tr(w^(2|Y|+|A|)) u_A (m <= 8), and the r_Y, 1 <= |Y| <= r+1, span a space "
          "of dimension sum_(j <= r) C(m-1,j) = dim Q_r (m <= 9)")


def matching(J, h):
    zeros, pairs, ones = [], [], []
    for i in range(h):
        if not J >> i & 1:
            zeros.append(i)
        elif zeros:
            pairs.append((zeros.pop(), i))
        else:
            ones.append(i)
    return pairs, ones


ok = True
for h in range(1, 15):
    cnt = {}
    for J in range(1 << h):
        p = len(matching(J, h)[0])
        cnt[pc(J), p] = cnt.get((pc(J), p), 0) + 1
    ok &= all(p <= w <= h - p and n == binom(h, p) - binom(h, p - 1) for (w, p), n in cnt.items())
check(ok, "bracket matching: mu_(h,p) words of weight w with p matched pairs, for p <= w <= h-p, h <= 14")


def det(M):
    """integer determinant (Bareiss)"""
    M = [list(row) for row in M]
    n, sign, prev = len(M), 1, 1
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i]), None)
        if p is None:
            return 0
        if p != i:
            M[i], M[p] = M[p], M[i]
            sign = -sign
        for r in range(i + 1, n):
            for c in range(i + 1, n):
                M[r][c] = (M[r][c] * M[i][i] - M[r][i] * M[i][c]) // prev
        prev = M[i][i]
    return sign * M[n - 1][n - 1]


ok = True
for h in range(1, 10):
    for w in range(h + 1):
        layer = [J for J in range(1 << h) if pc(J) == w]
        bal = [sum(1 << (b - 1) for b in Bt) for d in range(min(w, h - w) + 1)
               for Bt in itertools.combinations(range(1, h + 1), d) if all(b >= 2 * (i + 1) for i, b in enumerate(Bt))]
        ok &= len(bal) == len(layer) and abs(det([[int(J & B == B) for J in layer] for B in bal])) == 1
check(ok, "Lemma 3.4: the ballot monomials of size <= min(w,h-w) on the w-subsets: square, determinant +-1, h <= 9")

ok = True
for h in range(1, 9):
    for w in range(h + 1):
        layer = [J for J in range(1 << h) if pc(J) == w]
        rows = []
        for p in range(min(w, h - w) + 1):
            new = list(itertools.combinations(range(1, h + 1), p))
            evaluate = lambda B: sum(1 << j for j, J in enumerate(layer) if J & B == B)
            all_new = [evaluate(sum(1 << (b - 1) for b in B)) for B in new]
            ballot_new = [evaluate(sum(1 << (b - 1) for b in B)) for B in new
                          if all(b >= 2 * (i + 1) for i, b in enumerate(B))]
            ok &= rank_ints(rows + ballot_new) == rank_ints(rows + all_new) == binom(h, p)
            ok &= len(ballot_new) == binom(h, p) - binom(h, p - 1)
            rows += all_new
        ok &= rank_ints(rows) == len(layer)
check(ok, "Lemma 3.5: dim F_p(w) = C(h,p), ballot quotient bases, and saturation for p > min(w,h-w), h <= 8")

ok = True
for h in range(1, 13):
    for a in range(3):
        P = [J for J in range(1 << h) if pc(J) % 3 == a]
        rows = []
        for r in range(h // 2 + 1):
            rows += [sum(1 << t for t, J in enumerate(P) if J & A == A)
                     for At in itertools.combinations(range(h), r) for A in [sum(1 << i for i in At)]]
            L = lambda p: sum(1 for w in range(p, h - p + 1) if w % 3 == a)
            ok &= rank_ints(rows) == sum((binom(h, p) - binom(h, p - 1)) * min(r - p + 1, L(p)) for p in range(r + 1))
check(ok, "Proposition 3.6: dim E_r = sum_p mu_(h,p) min(r-p+1, L_p), all residues, r <= h/2, h <= 12")

ok = True
for m in range(4, 13):
    h, full = m - 1, (1 << m) - 1
    P = popcounts(m)
    Ys = np.arange(1 << m, dtype=np.int64)
    Hv = lambda B, A: ((2 * P[Ys & B] - P[Ys & A]) % 3 != 0)
    J_m = [J for J in range(1 << h) if (pc(J) - 2 * m) % 3 == 0]
    J_set = set(J_m)
    for k in range(2, m // 2 + 1):
        window = (P >= k) & (P <= m - k)
        vecs = []
        for J in J_m:
            pairs, ones = matching(J, h)
            moves = [(1 << x) | (1 << y) for x, y in pairs] + \
                    [sum(1 << v for v in ones[j:j + 3]) for j in range(0, len(ones) - 2, 3)]
            if len(moves) < k - 1:                       # J is not good for r = k-2
                continue
            moves = moves[:k - 1]
            blocks = moves + [full ^ sum(moves)]
            ok &= all((pc(J & B) - 2 * pc(B)) % 3 == 0 and pc(B) >= 2 for B in blocks) and blocks[-1] >> (m - 1) & 1
            prod = np.ones(1 << m, dtype=bool)
            for B in blocks:
                prod &= Hv(B, J & B)
            flat = [J]
            for B in moves:
                flat += [x ^ B for x in flat]
            ok &= len(set(flat)) == 1 << (k - 1) and all(x in J_set for x in flat)
            fsum = np.zeros(1 << m, dtype=bool)
            for x in flat:
                fsum ^= Hv(full, x)
            ok &= np.array_equal(prod, fsum) and not (prod & ~window).any()
            vecs.append(int.from_bytes(np.packbits(prod, bitorder="little").tobytes(), "little"))
        ok &= len(vecs) == rank_ints(vecs) == v_formula(m, k)
check(ok, "Lemma 3.7: for every good J, the sum of H over the flat = the product of the H_(M_i, J & M_i); these lie in "
          "N^(k), are independent and v(m,k) in number, 4 <= m <= 12")

MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]   # F_4 = {0, 1, w, w^2} as 0, 1, 2, 3
ok = True
for xi, yi, xj, yj in itertools.product((0, 1), repeat=4):
    z = lambda x, y: x ^ MUL[2][y]
    zb = lambda x, y: x ^ MUL[3][y]
    p = (xi & yj) ^ (xj & yi)
    t = xi | yi
    ok &= MUL[p][z(xi, yi)] ^ MUL[t][z(xj, yj)] == MUL[zb(xi, yi)][zb(xj, yj)]
    ok &= MUL[p][zb(xi, yi)] ^ MUL[t][zb(xj, yj)] == MUL[z(xi, yi)][z(xj, yj)]
check(ok, "Remark 3.9: nabla_i z_i = zbar_i zbar_j and nabla_i zbar_i = z_i z_j on the 16 values of (v_i, v_j)")

# ------------------------------------------------------------------ (3) Table 1 and the corollaries
TABLE = {1: [1, 1, 1], 2: [1, 1, 2, 4, 2], 3: [1, 1, 2, 5, 13, 14, 5], 4: [1, 1, 2, 5, 14, 40, 64, 49, 14],
         5: [1, 1, 2, 5, 14, 41, 121, 244, 287, 174, 42],
         6: [1, 1, 2, 5, 14, 41, 122, 364, 846, 1315, 1235, 627, 132],
         7: [1, 1, 2, 5, 14, 41, 122, 365, 1093, 2778, 5226, 6610, 5203, 2288, 429],
         8: [1, 1, 2, 5, 14, 41, 122, 365, 1094, 3280, 8828, 18986, 29776, 31811, 21658, 8437, 1430]}
check(all([b2(c, s) for s in range(2 * c + 1)] == row and b2(c, 2 * c + 1) == 0 for c, row in TABLE.items()),
      "Table 1 (c <= 8) = Theorem B, and b_(2,c,2c+1) = 0")
rank = lambda d, n: sum(b2(n - d, s) * binom(n, s) for s in range(n + 1))
check([rank(5, n) for n in range(7, 13)] == [260, 2179, 14572, 83360, 427120, 2024089] and rank(6, 12) == 1238899,
      "rk A_(5,2)(n) = 260, 2179, 14572, 83360, 427120, 2024089 (n = 7..12), rk A_(6,2)(12) = 1238899")
closed = {1: [1, 1, 1], 2: [1, 1, 2, 4, 2], 3: [1, 1, 2, 5, 13, 14, 5], 4: [1, 1, 2, 5, 14, 40, 64, 49, 14]}
check(all(rank(n - c, n) == sum(x * binom(n, s) for s, x in enumerate(closed[c])) for c in closed
          for n in range(c + 2, 60)), "Corollary 1.1: rk A_(n-c,2)(n), c <= 4, c+2 <= n < 60")
cat = lambda k: binom(2 * k, k) // (k + 1)
check(all(v_formula(m, k) == theta(m) - sum(binom(m - 1, j) for j in range(k - 1))
          for k in range(1, 21) for m in range(max(2 * k, 3 * k - 4), 80))
      and all(v_formula(2 * k, k) == cat(k) for k in range(1, 60)),
      "Corollary 3.10: (a) for m >= max(2k, 3k-4), k <= 20, m < 80; (b) v(2k,k) = Catalan, k < 60")
o = orbits2
diag = {2: lambda s: o(s) - 2 ** s + s,
        3: lambda s: o(s) - 1 - s * 2 ** (s - 1) + s + binom(s + 2, 4),
        4: lambda s: o(s) - 2 ** s - binom(s, 2) * 2 ** (s - 2) + s + binom(s, 2) + 3 * binom(s, 3) + 4 * binom(s, 4)
        + 6 * binom(s, 5) + 5 * binom(s, 6) + binom(s, 7)}
alt = {2: lambda s: sum(binom(s, m) * (theta(m) - 1) for m in range(4, s + 1)),
       3: lambda s: sum(binom(s, m) * (theta(m) - m) for m in range(6, s + 1)),
       4: lambda s: sum(binom(s, m) * (theta(m) - 1 - binom(m, 2)) for m in range(8, s + 1))}
check(all(b2(s - k, s) == diag[k](s) == alt[k](s) for k in (2, 3, 4) for s in range(k, 80)),
      "Corollary 3.11: the diagonals k = 2, 3, 4 in both closed forms, k <= s < 80")
P42 = lambda n: binom(n, 2) + 2 * binom(n, 3) + 5 * binom(n, 4) + 5 * binom(n, 5) + 6 * binom(n, 6) + binom(n - 1, 7)
A42 = lambda n: (gauss(n, 2) + 1 - n * (n - 1) * 2 ** (n - 1) + (n - 1) * binom(n, 2) + n * (n - 2) - binom(n, 3)
                 + n * binom(n + 1, 4) + P42(n))
check(all(A42(n) == rank(4, n) for n in range(5, 80)) and [A42(n) for n in range(5, 15)] ==
      [16, 147, 1009, 5763, 29137, 135728, 598554, 2545841, 10577294, 43295773],
      "Corollary 3.12: closed form = Theorem B, 5 <= n < 80; values 16, ..., 43295773 for n = 5..14")
check(all(sum(binom(s, m) * theta(m) for m in range(s + 1)) == o(s) for s in range(40))
      and all(sum(binom(n, s) * o(s) for s in range(n + 1)) == 2 ** n + gauss(n, 2) for n in range(40))
      and all(sum(binom(n, m) * 2 ** (n - m) * theta(m) for m in range(n + 1)) == (2 ** n + 1) * (2 ** (n - 1) + 1) // 3
              for n in range(1, 40)),
      "Remark 3.13: sum_m C(s,m) theta_m = o_s, sum_s C(n,s) o_s = 2^n + [n,2] = sum_m C(n,m) 2^(n-m) theta_m, n < 40")
rho = lambda n: gauss(n, 2) - (2 ** n - 1) * (n - 1) + n * binom(n, 2) - binom(n, 3) + binom(n, 4)
check(all(rank(3, n) == rho(n) for n in range(3, 60)) and [rho(n) for n in range(3, 9)] == [1, 11, 76, 421, 2052, 9248],
      "Corollary 1.2(b): Theorem B gives rk A_(3,2)(n) = rho_n, 3 <= n < 60 (1, 11, 76, 421, 2052, 9248)")
finish("two_rows")
