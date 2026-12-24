# Programs for "The 2-rank of subspace containment matrices"

This package accompanies the paper "The 2-rank of subspace containment matrices"
by Vijaykumar Singh; statement numbers refer to that paper. Each check prints `ok` or `FAIL`;
each program ends with `ALL CHECKS PASSED` or a nonzero exit status.

The table distinguishes checks from definitions, evaluations of proved
formulas, and results obtained using duality. The default run covers all
computer-dependent results. Two larger corroborating checks require `--full`:
the two-row invariant blocks at support 11 and the two-row incidence ranks
at ambient dimension 8. The two-row degree equations use seeded sampling,
as described below.

## Statement-to-program map

`C(n,s)` below denotes an ordinary binomial coefficient. Unnumbered statements
are identified by their section and adjacent numbered result. The output text
in the last column identifies the check in the program.

| ID | Statement in the paper | Program and printed check |
|---|---|---|
| C01 | Proposition 4.1 / Section 4.2: F has seven disjoint orbit sums and 798 monomials, one variable per column, with row-degree profiles (1,3,3) or (2,2,3) | `three_rows.py`: `seven disjoint orbit sums` and `F: 798 monomials` |
| C02 | Proposition 4.1: F is invariant under row permutations and x -> x+y, hence GL(3,2) | `three_rows.py`: `F is invariant` (exact polynomial identities) |
| C03 | Proposition 4.1: exactly 1855 products of at most three atoms cover [7] | `three_rows.py`: `1855 products` (exhaustive enumeration) |
| C04 | Proposition 4.1: witness values 0,0,1; the third witness lists all seven Fano points; L(F)=1 and L vanishes on all 1855 products | `three_rows.py`: `F(V1), F(V2), F(V3)` and `L(F) = 1` |
| C05 | Proposition 4.1: b_(3,3,7)=308 < a_(3,3,7)=309 | `three_rows.py`: the `b_(3,3,s)` and `a_(3,3,s)` lines, calculated independently from atom products and invariant constraints |
| C06 | Section 4.2: b_(3,3,s)=(1,1,2,6,24,104,254,308,182,42), s=0..9; a=b except at s=7; in particular the computed pairs at s=8,9 are (182,182),(42,42) | `three_rows.py`: the same two block-array lines; these checks include supports 7,8,9 |
| C07 | Section 4.2: dim I^(3,3)_7=5371; support-7 quotient dimension 1; ranks 1395,5370,17663,50818,130979 for n=6..10; defect C(n,7) | `three_rows.py`: `dim I^(3,3)_7 = 5371` and `rk A_(n-3,3)(n)` (binomial sums of the computed blocks) |
| C08 | Section 4.2: direct incidence ranks rk A_(4,3)(7)=5370 and rk A_(5,3)(8)=17663 | `incidence_ranks.py`: the two named rank lines, both orientations |
| C09 | Section 4.2 and the paragraph after Problem 7.1: F is the unique nonzero H-fixed natural GL(3,2)-invariant of row degree <=3 | `three_rows.py`: `Section 4.2 / Problem 7.1` (kernel dimensions 15 before and 1 after imposing H) |
| C10 | Section 4.2: the full column stabilizer of F is AGL(1,7), order 42 | `f_symmetry.py`: `all 5040 column permutations tested; Stab(F) = AGL(1,7)` |
| C11 | Section 4.2: AGL(1,7) normalizes H, order 21, and fixes F | `f_symmetry.py`: `H has order 21 and is normalized` and the stabilizer check |
| C12 | Section 4.2: the unweighted AGL sum has L_AGL(F)=0, unlike L_H(F)=1 | `f_symmetry.py`: `L_H(F) = 1; L_AGL(F) = 0` (all witness evaluations) |
| C13 | Section 4.2: AGL(1,7) intersect Aut(P)=H for cyclic Fano lines translating {0,1,3} | `f_symmetry.py`: `cyclic Fano lines`; also checks pair incidence and enumerates the 168 plane automorphisms |
| C14 | Section 4.3, after Proposition 4.3: b_(3,4,8)=6263 and b_(4,3,8)=6263 by duality | `support8.py`: `Section 4.3: b_(3,4,8)` (exact rank on 35135 frame orbits); the second value uses Theorem A(a) |
| C15 | Proposition 4.5: the eight placements Q_j lie in I^(3,4)_8 intersect V_[8] and are independent modulo C^(3,4)_8; L(R_i Q_j)=delta_ij | `three_rows.py`: the three `Proposition 4.5` lines (degree/support, GL(4,2) invariance, and the entire 8 by 8 pairing matrix) |
| C16 | Sections 1.4 and 3.7, following Corollary 3.12: direct ranks rk A_(4,2)(7)=rk A_(5,3)(7)=1009, correcting the quoted 505 | `incidence_ranks.py`: `rk A_(4,2)(7)` (both orientations and independent Python elimination) |
| C17 | Table 1: every displayed row c=1..8 | `two_rows.py`: `Table 1 (c <= 8)` (evaluation of Theorem B, including entries beyond support 11) |
| C18 | Table 1 caption and Computations section: direct two-row blocks through s=11 agree with Theorem B | `two_rows.py`: `a_(2,c,s) from sampled degree conditions` through s=10, or s=11 with `--full`; direct atom-product `b_(2,c,s)` through s=8. These are different ranges, not a direct atom-span check through s=11 |
| C19 | Computations section: rk A_(d,2)(n) agrees with Theorem B for n<=8 | `incidence_ranks.py`: `for all 2 <= d <= n <=` 7 by default, 8 with `--full` |
| C20 | Computations section, Lemmas 3.1-3.3: natural splitting dimensions, F4 invariant basis, degree conditions | `two_rows.py`: `Lemma 3.1` (all generator constraints, s<=5), `Lemma 3.2` and `Lemmas 3.1 and 3.3` (m<=11), `Lemma 3.3` (r_Y expansion m<=8, Q_r dimensions m<=9) |
| C21 | Computations section, Lemmas 3.4-3.5 and Proposition 3.6: ballot bases, layer filtration, residue-class evaluation dimensions | `two_rows.py`: `Lemma 3.4` (integer determinant +/-1, h<=9), `Lemma 3.5` (dimensions, quotient bases and saturation, h<=8), `Proposition 3.6` (all three residues, h<=12); `bracket matching` through h=14 |
| C22 | Computations section, Lemma 3.7: flat sums are products and give the claimed basis | `two_rows.py`: `Lemma 3.7`, 4<=m<=12 |
| C23 | Remark 3.9: nabla_i z_i=zbar_i zbar_j and its conjugate, checked on all 16 column pairs | `two_rows.py`: `Remark 3.9`, all 16 evaluations over F4 |
| C24 | Section 6, after Theorem 6.1: q=4, c=e=1, rank 1+n^2 and support-2 block dimension 2 | `other_fields.py`: `q = 4, e = 1`, direct matrices for n=2..5 and comparison with 1+n+2 C(n,2) |
| C25 | Section 6: c=e=2, dim C_n for n=2,3,4 is q+3, 2(q^2+q+1), (q^2+1)(q^2+q+1) | `other_fields.py`: `c = e = 2`, values [6,26,130] for q=3 and [7,42,357] for q=4 |
| C26 | Section 6: plane-line p-ranks 551,2226 and left-kernel dimensions 659,3571 for q=3,4 at n=5 | `other_fields.py`: `q = 3: rank 551` and `q = 4: rank 2226`, direct incidence matrices and transpose ranks |
| C27 | Section 6: hyperplane-supported kernel elements span dimensions 654,3561, strictly less than 659,3571 | `other_fields.py`: the same lines, explicitly builds every local kernel and checks that its embedded span annihilates the incidence matrix; q=2 is a control |
| C28 | Section 6: b_0..b_5=(1,1,3,13,55,110) for q=3, (1,1,4,26,224,800) for q=4 | `other_fields.py`: the two `b_0..b_5` lines, binomial inversion of the computed dimensions |
| C29 | Corollaries 1.1, 1.2(b), 3.10-3.12; Remark 3.13; Section 3.7 numerical rank examples | `two_rows.py`: the named corollary/remark lines and `rk A_(5,2)(n)`. These compare proved formulas: c<=4 ranks for n<60; rho_n for 3<=n<60; v(m,k) for k<=20,m<80 and Catalan values k<60; diagonals k=2,3,4 for s<80; rk A_(4,2)(n) for 5<=n<80 including all ten displayed values; the three sums for n<40; rk A_(5,2)(n) for n=7..12 and rk A_(6,2)(12)=1238899 |

The mathematical proofs supply the general implications from these checks,
including nonmembership, duality and independence of the eight lift classes.
Finite-range checks of theorems are corroboration, not proofs for all parameters.

## Requirements and running

- Python 3.9 or later and NumPy. `f_symmetry.py` uses only the standard library.
- A C compiler supporting GCC builtins; OpenMP is required by `support8.py`.
  Set `CC` to the compiler executable; otherwise `cc` or `gcc` is used.
- SageMath for `incidence_ranks.py` and `other_fields.py`, invoked with
  `sage -python`. Tested with SageMath 10.5. Set `SAGE` if it is not on PATH.
- A writable `programs/build/` for the two automatically compiled C helpers.
  `gf2rank.c` performs packed binary elimination for `two_rows.py`;
  `atom_span_orbits.c` computes the support-8 atom span with OpenMP.
- On Linux, `/usr/bin/time` is optional and supplies per-program peak RSS.

From the top folder of this repository:

```sh
python3 programs/run_all.py
python3 programs/run_all.py --full
python3 programs/run_all.py --no-sage
```

For the supplied environment:

```sh
export CC="$HOME/miniconda3/envs/sage-env/bin/x86_64-conda-linux-gnu-gcc"
export SAGE="$HOME/miniconda3/envs/sage-env/bin/sage"
export OMP_NUM_THREADS=20
# Needed when the usual ~/.sage cache is read-only, as in this sandbox:
export DOT_SAGE=$(mktemp -d /tmp/ranks-sage.XXXXXX)
python3 programs/run_all.py
```

For individual checks use `python3 programs/two_rows.py [--full]`,
`python3 programs/three_rows.py`, `python3 programs/f_symmetry.py`, or
`python3 programs/support8.py`. For the Sage programs use
`"$SAGE" -python programs/incidence_ranks.py [--full]` and
`"$SAGE" -python programs/other_fields.py`.
`--full` is supported only by `run_all.py`, `two_rows.py` and
`incidence_ranks.py`. Missing Sage is an incomplete default run and returns
nonzero; `--no-sage` explicitly requests a partial run and reports the skips.

## Running time and memory

The measured default run passed all six programs in 377.87 s (6 min 18 s),
with a peak RSS of 5057.2 MiB (about 4.94 GiB). The complete output is in `../PACKAGE_RUN.log`, with the audit in
`../PACKAGE_REPORT.md`. Times include subprocess startup and first-use C
compilation. Peak RSS is GNU time's maximum for a command and its descendants,
not the sum of simultaneously resident processes.

| Program | Default wall time | Peak RSS | Extra work with `--full` |
|---|---:|---:|---|
| `two_rows.py` | 21.07 s | 212.0 MiB | Support 11; time and memory not measured |
| `three_rows.py` | 1.92 s | 125.8 MiB | Same checks |
| `f_symmetry.py` | 0.39 s | 10.5 MiB | Same checks |
| `support8.py` | 35.45 s | 41.9 MiB | Same checks |
| `incidence_ranks.py` | 157.99 s | 5057.2 MiB | Two-row incidence sweep at n=8; time and memory not measured |
| `other_fields.py` | 161.05 s | 1208.6 MiB | Same checks |

Measured on an Intel Core i7-12700 (20 hardware threads), with
`OMP_NUM_THREADS=20`, Python 3.14.7 / NumPy 2.5.3, and SageMath 10.5
using Python 3.9.25 / NumPy 1.26.4. Allow at least 6 GiB of available
memory even for the default suite: the n=8, e=3 incidence matrix is large.


`--full` was not run for this revision. The legacy package budgeted about
6 GiB for its full suite, which included computations now removed. Do not
interpret that as a measurement of this shortened suite. For planning, allow
6 GiB free memory and several additional minutes for support 11 and the
n=8 two-row incidence matrices; their time and peak memory remain unmeasured
here. All other checks are identical in default and full mode.

## Arithmetic and randomness

Every rank and polynomial operation uses exact integers or finite fields;
there is no floating-point rank tolerance. All checks are deterministic
except the selection of degree equations in `two_rows.invariant_blocks`.
That routine uses NumPy's `default_rng(1)` and, for each c<s, takes
`64*(floor(o_s/64)+2)` random combinations of the forbidden ANF coefficients.
This exceeds the number o_s of unknown orbit values by at least 65.
The sampled rank can only be smaller than the full constraint rank, so its
reported invariant dimension can only be too large. The output labels this
sampling explicitly. It does not enumerate all degree equations or certify
the sampled kernel against every equation.

Under the model of independent uniform random bits, the chance of missing
rank is below 2^-65 for each block, and below 66*2^-65 < 2^-58 across the
full range s<=11. The actual run uses a fixed pseudorandom seed for
reproducibility; the probabilistic bound is not a deterministic certificate.
The separate atom-span check through s=8 and the lemma checks are deterministic.
