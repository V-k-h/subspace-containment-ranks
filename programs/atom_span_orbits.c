/* The atom block b_{3,c,s} in orbit coordinates (used by support8.py).
 *
 * The block of exact support [s] of C^{(c,3)} is spanned by the Moebius projections of the functions
 * [rowspace(X) <= L^perp], L <= F_2^s of dimension m <= c. On a frame X with nonzero columns v_1..v_s this projection is
 *   g_L(X) = [ the s tensors v_k (x) lambda_k in F_2^3 (x) F_2^m are linearly independent ],
 * where lambda_k in F_2^m is the k-th column of a basis matrix of L (it vanishes unless 3m >= s).
 * Input (stdin, binary): int32 s, mmin, mmax, norb; then norb*s bytes (orbit representatives, column values 1..7);
 * Output: "number_of_L rank".
 * Build: cc -O2 -fopenmp atom_span_orbits.c -o atom_span_orbits
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int s, mmin, mmax, norb, nw;
static unsigned char *reps;
static uint64_t **basis;          /* basis[col] = row with lowest set bit col, or NULL */
static long rankv = 0;

static int independent(const int *u) {
    int b[16] = {0};
    for (int k = 0; k < s; k++) {
        int x = u[k];
        while (x) {
            int t = 31 - __builtin_clz(x);
            if (!b[t]) { b[t] = x; break; }
            x ^= b[t];
        }
        if (!x) return 0;
    }
    return 1;
}

static void eval_row(const int *lam, int m, uint64_t *row) {
    int tens[8][32];
    for (int v = 0; v < 8; v++)
        for (int l = 0; l < (1 << m); l++) {
            int t = 0;
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < m; j++)
                    if (((v >> i) & 1) && ((l >> j) & 1)) t |= 1 << (i * m + j);
            tens[v][l] = t;
        }
    memset(row, 0, nw * sizeof(uint64_t));
    int u[16];
    for (int o = 0; o < norb; o++) {
        const unsigned char *x = reps + (size_t)o * s;
        for (int k = 0; k < s; k++) u[k] = tens[x[k]][lam[k]];
        if (independent(u)) row[o >> 6] |= 1ULL << (o & 63);
    }
}

static void insert(uint64_t *row) {
    for (int w = 0; w < nw; w++) {
        while (row[w]) {
            int col = w * 64 + __builtin_ctzll(row[w]);
            if (!basis[col]) {
                basis[col] = malloc(nw * sizeof(uint64_t));
                memcpy(basis[col], row, nw * sizeof(uint64_t));
                rankv++;
                return;
            }
            uint64_t *b = basis[col];
            for (int v = w; v < nw; v++) row[v] ^= b[v];
        }
    }
}

int main(void) {
    int hdr[4];
    if (fread(hdr, sizeof(int), 4, stdin) != 4) return 1;
    s = hdr[0]; mmin = hdr[1]; mmax = hdr[2]; norb = hdr[3];
    nw = (norb + 63) / 64;
    reps = malloc((size_t)norb * s);
    if (fread(reps, 1, (size_t)norb * s, stdin) != (size_t)norb * s) return 1;
    basis = calloc((size_t)nw * 64, sizeof(uint64_t *));
    long nL = 0;
    const int BATCH = 512;
    int (*lams)[16] = malloc(sizeof(int[16]) * BATCH);
    int *ms = malloc(sizeof(int) * BATCH);
    uint64_t *rows = malloc(sizeof(uint64_t) * (size_t)nw * BATCH);
    int nb = 0;
    for (int m = mmin; m <= mmax; m++) {
        /* all m-dimensional subspaces of F_2^s as reduced row echelon matrices */
        for (unsigned P = 0; P < (1u << s); P++) {
            if (__builtin_popcount(P) != m) continue;
            int piv[16], np = 0;
            for (int j = 0; j < s; j++) if (P >> j & 1) piv[np++] = j;
            int fr[64], fc[64], nf = 0;     /* free positions (row, column) */
            for (int r = 0; r < m; r++)
                for (int j = piv[r] + 1; j < s; j++)
                    if (!(P >> j & 1)) { fr[nf] = r; fc[nf] = j; nf++; }
            for (unsigned long f = 0; f < (1ul << nf); f++) {
                unsigned rowsv[16];
                for (int r = 0; r < m; r++) rowsv[r] = 1u << piv[r];
                for (int q = 0; q < nf; q++) if (f >> q & 1) rowsv[fr[q]] |= 1u << fc[q];
                for (int k = 0; k < s; k++) {
                    int l = 0;
                    for (int r = 0; r < m; r++) if (rowsv[r] >> k & 1) l |= 1 << r;
                    lams[nb][k] = l;
                }
                ms[nb] = m;
                nb++; nL++;
                if (nb == BATCH) {
                    #pragma omp parallel for schedule(dynamic, 8)
                    for (int i = 0; i < nb; i++) eval_row(lams[i], ms[i], rows + (size_t)i * nw);
                    for (int i = 0; i < nb; i++) insert(rows + (size_t)i * nw);
                    nb = 0;
                }
            }
        }
    }
    #pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < nb; i++) eval_row(lams[i], ms[i], rows + (size_t)i * nw);
    for (int i = 0; i < nb; i++) insert(rows + (size_t)i * nw);
    printf("%ld %ld\n", nL, rankv);
    return 0;
}
