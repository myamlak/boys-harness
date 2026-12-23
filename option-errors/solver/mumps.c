/* Solves one sparse system with MUMPS for every combination of twelve options.
   usage: mumps SYSTEM SOLUTIONS
   SYSTEM holds int n, int nz, int rows[nz], int cols[nz], double values[nz], double b[n].
   SOLUTIONS receives the 4096 solutions; a failed run is written as zeros.
   The options, in the order of the bits of the setting (highest first), base value first:
     refinement   three steps, or none
     pivoting     partial pivoting with threshold 0.1, or none
     small pivots kept, or replaced by a small number chosen by MUMPS
     scaling      automatic, or none
     matching     automatic, or none
     precision    factorisation in double, or in single precision
     residual     residuals of the refinement in double, or in single precision
     ordering     chosen by MUMPS, or approximate minimum degree
     solution     kept in double, or in single precision between the refinement steps
     zero pivots  not looked for, or detected and treated by MUMPS
     transpose    the matrix is factorised, or its transpose
     dropping     all matrix elements are factorised, or those below 1e-6 of the largest in their column are left out */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dmumps_c.h"
#include "smumps_c.h"
#include "mpi.h"

static int n, nz, *row, *col;
static double *val, *rhs, *top;    /* top: largest element of each column */

/* d = b - A x, computed in single precision */
static void single_residual(const double* x, double* d) {
    float* f = malloc(sizeof(float) * n);
    for (int i = 0; i < n; ++i) f[i] = (float)rhs[i];
    for (int i = 0; i < nz; ++i) f[row[i] - 1] -= (float)val[i] * (float)x[col[i] - 1];
    for (int i = 0; i < n; ++i) d[i] = f[i];
    free(f);
}

/* One factorisation and up to 1 + steps solutions; returns 0 or the error code of MUMPS. */
#define SOLVER(NAME, STRUC, CALL, REAL)                                                          \
static int NAME(const int* o, double* x) {                                                       \
    STRUC id; memset(&id, 0, sizeof id);                                                         \
    id.job = -1; id.par = 1; id.sym = 0; id.comm_fortran = -987654; CALL(&id);                   \
    id.icntl[0] = id.icntl[1] = id.icntl[2] = -1; id.icntl[3] = 0;                               \
    int m = 0; int* ir = malloc(sizeof(int) * nz); int* jc = malloc(sizeof(int) * nz);           \
    REAL* v = malloc(sizeof(REAL) * nz); REAL* r = malloc(sizeof(REAL) * n);                     \
    double* d = malloc(sizeof(double) * n);                                                      \
    for (int i = 0; i < nz; ++i) {                                                               \
        if (o[11] && fabs(val[i]) < 1e-6 * top[col[i] - 1]) continue;                            \
        v[m] = (REAL)val[i]; ir[m] = row[i]; jc[m++] = col[i];                                   \
    }                                                                                            \
    id.n = n; id.nnz = m; id.irn = o[10] ? jc : ir; id.jcn = o[10] ? ir : jc; id.a = v;          \
    id.icntl[8] = o[10] ? 0 : 1; id.icntl[23] = o[9];                                            \
    id.icntl[9] = 0;                                /* no refinement inside MUMPS */             \
    id.icntl[13] = 200;                             /* extra workspace in per cent */            \
    id.cntl[0] = o[1] ? 0.0 : 0.1; id.cntl[3] = o[2] ? 0.0 : -1.0;                               \
    id.icntl[7] = o[3] ? 0 : 77; id.icntl[5] = o[4] ? 0 : 7; id.icntl[6] = o[7] ? 0 : 7;          \
    id.job = 4; CALL(&id);                                                                       \
    while ((id.infog[0] == -9 || id.infog[0] == -8) && id.icntl[13] < 100000) {                  \
        id.icntl[13] *= 5; id.job = 4; CALL(&id);                                                \
    }                                                                                            \
    int code = id.infog[0] < 0 ? id.infog[0] : 0;                                                \
    memset(x, 0, sizeof(double) * n);                                                            \
    for (int step = 0; !code && step <= (o[0] ? 0 : 3); ++step) {                                \
        memcpy(d, rhs, sizeof(double) * n);                                                      \
        if (step && !o[6]) for (int i = 0; i < nz; ++i) d[row[i] - 1] -= val[i] * x[col[i] - 1]; \
        if (step && o[6]) single_residual(x, d);                                                 \
        double big = 0; for (int i = 0; i < n; ++i) big = fmax(big, fabs(d[i]));                 \
        if (!(big > 0) || !isfinite(big)) break;                                                 \
        for (int i = 0; i < n; ++i) r[i] = (REAL)(d[i] / big);                                   \
        id.rhs = r; id.job = 3; CALL(&id);                                                       \
        if (id.infog[0] < 0) code = id.infog[0];                                                 \
        for (int i = 0; i < n; ++i) x[i] += big * (double)r[i];                                  \
        if (o[8]) for (int i = 0; i < n; ++i) x[i] = (float)x[i];                                \
    }                                                                                            \
    id.job = -2; CALL(&id); free(v); free(r); free(d); free(ir); free(jc);                                           \
    return code;                                                                                 \
}
SOLVER(solve_double, DMUMPS_STRUC_C, dmumps_c, double)
SOLVER(solve_single, SMUMPS_STRUC_C, smumps_c, float)

int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); FILE* g = fopen(argv[2], "wb");
    MPI_Init(&argc, &argv);
    if (fread(&n, 4, 1, f) != 1 || fread(&nz, 4, 1, f) != 1) return 1;
    row = malloc(4 * nz); col = malloc(4 * nz); val = malloc(8 * nz); rhs = malloc(8 * n);
    double* x = malloc(8 * n);
    if (fread(row, 4, nz, f) + fread(col, 4, nz, f) + fread(val, 8, nz, f) + fread(rhs, 8, n, f) != 3ul * nz + n) return 1;
    top = calloc(n, 8); for (int i = 0; i < nz; ++i) top[col[i] - 1] = fmax(top[col[i] - 1], fabs(val[i]));
    for (int s = 0; s < 4096; ++s) {
        int o[12]; for (int i = 0; i < 12; ++i) o[i] = (s >> (11 - i)) & 1;
        int code = o[5] ? solve_single(o, x) : solve_double(o, x);
        if (code) memset(x, 0, 8 * n);
        fwrite(x, 8, n, g);
    }
    MPI_Finalize(); return 0;
}
