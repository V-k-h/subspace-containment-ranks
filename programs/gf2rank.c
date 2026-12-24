/* GF(2) rank of packed rows (helper for common.py).
 * stdin: int32 nrows, int32 nwords, then nrows*nwords uint64 (bit k of word w = column 64w+k).
 * stdout: "r1 r2", the rank of the first nrows-1 rows and the rank of all rows.
 * Build: gcc -O3 gf2rank.c -o gf2rank
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

int main(void) {
    int hdr[2];
    if (fread(hdr, sizeof(int), 2, stdin) != 2) return 1;
    long nrows = hdr[0], nw = hdr[1];
    uint64_t **basis = calloc((size_t)nw * 64, sizeof(uint64_t *));
    uint64_t *row = malloc(nw * sizeof(uint64_t));
    long rank = 0, r1 = 0;
    for (long i = 0; i < nrows; i++) {
        if (fread(row, sizeof(uint64_t), nw, stdin) != (size_t)nw) return 1;
        if (i == nrows - 1) r1 = rank;
        for (long w = 0; w < nw; w++) {
            while (row[w]) {
                long col = w * 64 + __builtin_ctzll(row[w]);
                if (!basis[col]) {
                    basis[col] = malloc(nw * sizeof(uint64_t));
                    memcpy(basis[col], row, nw * sizeof(uint64_t));
                    rank++;
                    goto next;
                }
                uint64_t *b = basis[col];
                for (long v = w; v < nw; v++) row[v] ^= b[v];
            }
        }
    next:;
    }
    printf("%ld %ld\n", r1, rank);
    return 0;
}
