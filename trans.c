/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    /* Loop variables: used as loop counters only. */
    int i, j, k, r, c, p, q;
    /* The only other locals: 12 ints. v[0..7] hold one row segment of A. */
    int v[12];

    if (M == 32 && N == 32) {
        /* A and B are 256KB apart and rows are 128 bytes, so A[i][j] and
           B[i][j] share a set. Copy each 8x8 block of A to the same place in
           B: one line of A is read once and one line of B is written once.
           The 8 lines of the block in B sit in 8 different sets, so the block
           is then transposed in place without a miss. 16 misses per block. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 8; k++) {
                    for (r = 0; r < 8; r++)
                        v[r] = A[i + k][j + r];
                    for (r = 0; r < 8; r++)
                        B[j + k][i + r] = v[r];
                }
                for (k = 0; k < 8; k++) {
                    for (r = k + 1; r < 8; r++) {
                        v[8] = B[j + k][i + r];
                        B[j + k][i + r] = B[j + r][i + k];
                        B[j + r][i + k] = v[8];
                    }
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /* Rows are 256 bytes, so rows r and r+4 of each matrix share a set
           and an 8x8 block occupies only 4 sets. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                if (i != j) {
                    /* A and B use different sets. Of the four 4x4 sub-blocks,
                       (0,0) and (0,1) share the A rows and (0,0) and (1,0)
                       share the B rows, so visit (0,0)(1,0)(1,1)(0,1) and
                       keep 12 values of (0,1) in v while A rows 0..2 are
                       loaded. Its last row is read again: 17 misses. */
                    for (k = 0; k < 3; k++) {
                        for (r = 0; r < 4; r++)
                            B[j + r][i + k] = A[i + k][j + r];
                        for (r = 0; r < 4; r++)
                            v[4 * k + r] = A[i + k][j + 4 + r];
                    }
                    for (r = 0; r < 4; r++)
                        B[j + r][i + 3] = A[i + 3][j + r];
                    for (k = 4; k < 8; k++)
                        for (r = 0; r < 4; r++)
                            B[j + r][i + k] = A[i + k][j + r];
                    for (k = 4; k < 8; k++)
                        for (r = 0; r < 4; r++)
                            B[j + 4 + r][i + k] = A[i + k][j + 4 + r];
                    for (k = 0; k < 3; k++)
                        for (r = 0; r < 4; r++)
                            B[j + 4 + r][i + k] = v[4 * k + r];
                    for (r = 0; r < 4; r++)
                        B[j + 4 + r][i + 3] = A[i + 3][j + 4 + r];
                } else {
                    /* A and B use the same 4 sets, and so do B rows r and
                       r+4. Read whole lines of A into v[0..7] and scatter
                       them so that B sub-block (q,p) holds A sub-block (p,q):
                       each line of A and B is then touched once or twice.
                       Transpose the four sub-blocks in place afterwards. */
                    for (k = 0; k < 4; k++) {
                        for (r = 0; r < 8; r++)
                            v[r] = A[i + k][j + r];
                        for (r = 0; r < 4; r++)
                            B[j + k][i + r] = v[r];
                        for (r = 0; r < 4; r++)
                            v[8 + r] = v[4 + r];
                        for (r = 0; r < 8; r++)
                            v[r] = A[i + k + 4][j + r];
                        for (r = 0; r < 4; r++) {
                            B[j + k + 4][i + r] = v[8 + r];
                            B[j + k + 4][i + 4 + r] = v[4 + r];
                        }
                        for (r = 0; r < 4; r++)
                            B[j + k][i + 4 + r] = v[r];
                    }
                    for (p = 0; p < 8; p += 4) {
                        for (q = 0; q < 8; q += 4) {
                            for (r = 0; r < 4; r++) {
                                for (c = r + 1; c < 4; c++) {
                                    v[0] = B[j + p + r][i + q + c];
                                    B[j + p + r][i + q + c] = B[j + p + c][i + q + r];
                                    B[j + p + c][i + q + r] = v[0];
                                }
                            }
                        }
                    }
                }
            }
        }
    } else {
        /* Other sizes (61x67 is graded). Rows are not a multiple of 32 bytes,
           so blocks cannot be aligned to lines and every 8x8 block loses a
           line on each side. 8 columns by 23 rows measured the fewest misses. */
        for (i = 0; i < N; i += 23) {
            for (j = 0; j < M; j += 8) {
                for (k = i; k < i + 23 && k < N; k++) {
                    for (r = 0; r < 8 && j + r < M; r++)
                        v[r] = A[k][j + r];
                    for (r = 0; r < 8 && j + r < M; r++)
                        B[j + r][k] = v[r];
                }
            }
        }
    }
}

/*
 * You can define additional transpose functions below. We've defined
 * a simple one below to help you get started.
 */

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);

    /* Register any additional transpose functions */
    registerTransFunction(trans, trans_desc);

}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}

