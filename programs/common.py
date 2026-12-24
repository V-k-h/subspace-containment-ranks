"""Shared code for the programs accompanying "The 2-rank of subspace containment matrices".

Conventions. Vectors of F_2^n are integers (bit i = coordinate i). A subspace is the frozenset of its vectors. A frame
with e rows and s columns is a tuple of s column vectors in F_2^e; in the tables over all frames, the frame is the integer
sum_k v_k << (e*k). A monomial in the entries of a frame is given by the same encoding: bit (e*k + r) stands for the
entry in row r and column k (for e = 3, the column value v_k = x_k + 2 y_k + 4 z_k).
"""
import os, sys, time, itertools, struct, subprocess, shutil
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.join(HERE, "build")
_T0 = time.time()
_OK = True


def check(cond, msg):
    """print one result line; remember failures"""
    global _OK
    _OK &= bool(cond)
    print(("ok   " if cond else "FAIL ") + msg + f"  [{time.time() - _T0:.0f}s]", flush=True)
    return bool(cond)


def finish(name):
    print(f"{name}: ALL CHECKS PASSED" if _OK else f"{name}: SOME CHECKS FAILED", flush=True)
    sys.exit(0 if _OK else 1)


# ------------------------------------------------------------------ subspaces and Gaussian binomials
def gauss(n, k):
    if k < 0 or k > n:
        return 0
    num = den = 1
    for i in range(k):
        num *= 2 ** (n - i) - 1
        den *= 2 ** (k - i) - 1
    return num // den


def span(vectors):
    S = {0}
    for b in vectors:
        S |= {x ^ b for x in S}
    return frozenset(S)


def subspaces(n, k):
    """all k-dimensional subspaces of F_2^n, as frozensets, from their reduced echelon bases"""
    out = []
    for piv in itertools.combinations(range(n), k):
        free = [[j for j in range(n) if j > p and j not in piv] for p in piv]
        for bits in itertools.product(*[range(1 << len(f)) for f in free]):
            basis = []
            for p, f, b in zip(piv, free, bits):
                v = 1 << p
                for t, j in enumerate(f):
                    if b >> t & 1:
                        v |= 1 << j
                basis.append(v)
            out.append(span(basis))
    return out


def rank_ints(rows):
    """GF(2) rank of vectors given as Python integers"""
    piv = {}
    for v in rows:
        while v:
            h = v.bit_length() - 1
            p = piv.get(h)
            if p is None:
                piv[h] = v
                break
            v ^= p
    return len(piv)


# ------------------------------------------------------------------ the formulas of Theorem B (two rows)
def binom(n, k):
    from math import comb
    return comb(n, k) if 0 <= k <= n else 0


def orbits2(s):
    """o_s = (3^(s-1)+1)/2, the number of partitions of [s] into at most three blocks"""
    return 1 if s == 0 else (3 ** (s - 1) + 1) // 2


def theta(m):
    """theta_m = (2^(m-1) + (-1)^m)/3, with theta_0 = 1"""
    return 1 if m == 0 else (2 ** (m - 1) + (-1) ** m) // 3


def v_formula(m, k):
    """v(m,k) of Theorem B, for m >= 2k"""
    h, out = m - 1, 0
    for p in range(h // 2 + 1):
        L = sum(1 for w in range(p, h - p + 1) if (w - 2 * m) % 3 == 0)
        out += (binom(h, p) - binom(h, p - 1)) * max(0, L - max(0, k - 1 - p))
    return out


def b2(c, s):
    """b_{2,c,s} = a_{2,c,s}: o_s for s <= c (Theorem A(c)), and the binomial sum of Theorem B for s > c"""
    if s <= c:
        return orbits2(s)
    k = s - c
    return sum(binom(s, m) * v_formula(m, k) for m in range(2 * k, s + 1))


# ------------------------------------------------------------------ C helpers
def executable(name, flags=("-O2",)):
    """compile programs/<name>.c into programs/build/<name> if needed"""
    os.makedirs(BUILD, exist_ok=True)
    src, exe = os.path.join(HERE, name + ".c"), os.path.join(BUILD, name)
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        cc = os.environ.get("CC") or shutil.which("cc") or shutil.which("gcc")
        if cc is None:
            raise RuntimeError("no C compiler found; set CC")
        subprocess.run([cc, *flags, src, "-o", exe], check=True)
    return exe


def gf2_rank(rows):
    """(rank of all rows but the last, rank of all rows) for packed uint64 rows"""
    exe = executable("gf2rank", ("-O3",))
    data = struct.pack("2i", rows.shape[0], rows.shape[1]) + np.ascontiguousarray(rows).tobytes()
    out = subprocess.run([exe], input=data, capture_output=True, check=True).stdout.split()
    return int(out[0]), int(out[1])


# ------------------------------------------------------------------ frames, atoms and blocks
def canonical_tuples(e, s):
    """one s-tuple of nonzero vectors of F_2^e from each GL(e,2)-orbit: the vectors that first enlarge the span are
    the unit vectors, in order"""
    out = []

    def rec(cols, r):
        if len(cols) == s:
            out.append(tuple(cols))
            return
        for v in range(1, 1 << r):
            rec(cols + [v], r)
        if r < e:
            rec(cols + [1 << r], r + 1)
    rec([], 0)
    return out


def _independent(T, S):
    """boolean array: the columns S of the tuples T (2-dim int array) are linearly independent"""
    ok = np.ones(len(T), dtype=bool)
    for k in range(1, len(S) + 1):
        for sub in itertools.combinations(S, k):
            x = np.zeros(len(T), dtype=T.dtype)
            for i in sub:
                x ^= T[:, i]
            ok &= x != 0
    return ok


def to_int(bits):
    return int.from_bytes(np.packbits(np.asarray(bits, dtype=np.uint8), bitorder="little").tobytes(), "little")


def atom_block(c, e, s):
    """b_{e,c,s}: the rank of the products of at most c atoms covering [s], as functions on the GL(e,2)-orbits of
    s-tuples of nonzero vectors. A product of atoms is 1 on a tuple iff the columns in each atom's support are
    independent (an atom of a single column is 1 on nonzero columns), and nested supports are redundant."""
    if s == 0:
        return 1
    T = np.array(canonical_tuples(e, s), dtype=np.int64)
    subsets = [S for size in range(2, e + 1) for S in itertools.combinations(range(s), size)]
    ind = {S: to_int(_independent(T, S)) for S in subsets}
    allones = (1 << len(T)) - 1
    rows = []

    def rec(start, chosen, cover):
        excess = len(chosen) + (s - bin(cover).count("1"))       # atoms used plus columns still to be covered
        if excess <= c:
            v = allones
            for S in chosen:
                v &= ind[S]
            rows.append(v)
        if len(chosen) == c or excess - (c - len(chosen)) * (e - 1) > c:   # each further atom lowers excess by <= e-1
            return
        for j in range(start, len(subsets)):
            S = subsets[j]
            if any(set(S) <= set(U) or set(U) <= set(S) for U in chosen):
                continue
            rec(j + 1, chosen + [S], cover | sum(1 << i for i in S))
    rec(0, [], 0)
    return rank_ints(rows)


def invariant_block(c, e, s):
    """a_{e,c,s}: the dimension of the GL(e,2)-invariant polynomials whose monomials use every one of the s columns and
    have degree <= c in each row: the kernel of (g + 1) for the row transpositions and one transvection, which
    generate GL(e,2), on the span of these monomials"""
    full = (1 << e) - 1
    mons = []

    def rec(j, cur, cnt):
        if j == s:
            mons.append(tuple(cur))
            return
        for m in range(1, full + 1):
            if any((m >> r) & 1 and cnt[r] >= c for r in range(e)):
                continue
            for r in range(e):
                cnt[r] += (m >> r) & 1
            cur.append(m)
            rec(j + 1, cur, cnt)
            cur.pop()
            for r in range(e):
                cnt[r] -= (m >> r) & 1
    rec(0, [], [0] * e)
    if e == 1:
        return len(mons)

    def swap(m, r):
        b1, b2 = (m >> r) & 1, (m >> (r + 1)) & 1
        return (m & ~(3 << r)) | (b1 << (r + 1)) | (b2 << r)

    def transvection(mon):                  # the variable of row 0 is replaced by the sum of rows 0 and 1
        opts = [(m, (m & ~1) | 2) if m & 1 else (m,) for m in mon]
        out = {}
        for t in itertools.product(*opts):
            out[t] = out.get(t, 0) ^ 1
        return out
    gens = [lambda mon, r=r: {tuple(swap(m, r) for m in mon): 1} for r in range(e - 1)] + [transvection]
    index, vecs = {}, []
    for mon in mons:
        v = 0
        for gi, g in enumerate(gens):
            img = dict(g(mon))
            img[mon] = img.get(mon, 0) ^ 1
            for t, cf in img.items():
                if cf:
                    v ^= 1 << index.setdefault((gi, t), len(index))
        vecs.append(v)
    return len(mons) - rank_ints(vecs)
