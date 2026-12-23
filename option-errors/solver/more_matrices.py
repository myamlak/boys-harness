"""Second set of test systems: the real square examples of PyAMG and the example g20 of SuperLU, as they are and with rows and columns
multiplied by random powers of ten.  usage: python3 more_matrices.py FOLDER [g20.rua]"""
import os, sys
import numpy as np, scipy.io, scipy.sparse as sp
from pyamg.gallery import load_example
out = sys.argv[1]; os.makedirs(out, exist_ok=True); rng = np.random.default_rng(11)
S = {n: load_example(n)["A"] for n in ("airfoil", "bar", "knot", "local_disc_galerkin_diffusion", "recirc_flow", "unit_cube", "unit_square")}
S["local_galerkin"] = S.pop("local_disc_galerkin_diffusion")
if len(sys.argv) > 2:                     # Harwell-Boeing file with fixed columns: 5 characters for an index, 15 for a value
    L = open(sys.argv[2]).read().split("\n"); n1, n2, n3 = (int(v) for v in L[1].split()[1:4]); k = int(L[2].split()[1])
    cut = lambda lines, w, f: np.array([f(s[q:q + w]) for s in lines for q in range(0, len(s.rstrip()), w)])
    start, row, val = cut(L[4:4 + n1], 5, int), cut(L[4 + n1:4 + n1 + n2], 5, int), cut(L[4 + n1 + n2:4 + n1 + n2 + n3], 15, float)
    S["g20"] = sp.csc_matrix((val, row - 1, start - 1), shape=(k, k))
for n in sorted(S):
    A = sp.csr_matrix(S[n]).astype(float); k = A.shape[0]
    scipy.io.mmwrite(os.path.join(out, n + ".mtx"), A, symmetry="general")
    D, E = (sp.diags(10.0 ** rng.integers(-4, 5, k)) for _ in range(2))
    scipy.io.mmwrite(os.path.join(out, n + "_scaled.mtx"), sp.csr_matrix(D @ A @ E), symmetry="general")
