"""Test systems: the real square matrices of the SuiteSparse collection with at least 60 rows that come in
Matrix Market format with the source of the SuiteSparse 7.6.1 libraries.  Structurally singular ones are skipped."""
import os, sys
import numpy as np, scipy.io, scipy.sparse as sp
from scipy.sparse.csgraph import structural_rank
NAMES = ["494_bus", "Pd", "adder_dcop_05", "bayer10", "bfwa62", "bcsstk13", "c-62", "cryg2500", "hangGlider_2", "impcol_a",
         "nnc1374", "olm1000", "olm500", "rajat01", "rajat19", "tumorAntiAngiogenesis_2", "west0067", "west0497", "xenon1", "zenios"]
def load(folder, name):
    p = os.path.join(folder, name)
    A = scipy.io.mmread(p + ".mtx")
    A = sp.csr_matrix(A).astype(float); A.sum_duplicates(); A.eliminate_zeros(); A.sort_indices()
    return A
def read(folder):
    here = sorted(f[:-4] for f in os.listdir(folder) if f.endswith(".mtx"))
    for q in [q for q in NAMES if q in here] or here:          # another folder: all its matrices
        A = load(folder, q); r = structural_rank(A)
        if r < A.shape[0]: print("left out, structurally singular:", q); continue
        yield q, A
def solution(A): return np.random.default_rng(7).uniform(0.5, 1.5, A.shape[0])
def rhs(A): return A @ solution(A)
def residual(A, x, b):
    """Residual of each equation divided by the size of its terms (computed in extended precision)."""
    A = A.tocoo(); x = np.asarray(x, np.longdouble); v = A.data.astype(np.longdouble) * x[A.col]
    r = b.astype(np.longdouble).copy(); np.subtract.at(r, A.row, v)
    s = np.abs(b).astype(np.longdouble); np.add.at(s, A.row, np.abs(v))
    return np.where(s > 0, r / np.where(s > 0, s, 1), 0).astype(float)
if __name__ == "__main__":
    for q, A in read(sys.argv[1]):
        P = A.copy(); P.data[:] = 1; s = abs(P - P.T).nnz / A.nnz
        print("%-28s n=%6d nz=%8d  max/min %.0e  zero diag %d nonsym %.2f" % (q, A.shape[0], A.nnz, abs(A.data).max() / abs(A.data).min(), (A.diagonal() == 0).sum(), s))
