import itertools, json, os, subprocess, sys
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"   # repeatable results
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "..")]
import analyse, matrices
folder, out = sys.argv[1:3]
TMP = "/tmp/oe-solver-%d" % os.getpid()
exe = TMP + ".exe"
subprocess.run(["gcc", "-O2", "-w", "-I/usr/include/mumps_seq", H + "/mumps.c", "-o", exe, "-ldmumps_seq", "-lsmumps_seq", "-lmumps_common_seq", "-lpord_seq", "-lmpiseq_seq", "-lopenblas", "-lm"], check=True)
from pypardiso import PyPardisoSolver
def pardiso(A, b):
    r = {}
    for c in itertools.product((0, 1), repeat=6):
        s = PyPardisoSolver(mtype=11)
        ip = {1: 1, 2: (3, 0)[c[4]], 8: (2, 0)[c[0]], 10: (13, 8)[c[1]], 11: (1, 0)[c[2]], 13: (1, 0)[c[3]], 18: 0, 24: (0, 1)[c[5]], 35: 0}
        for q, v in ip.items(): s.set_iparm(q, v)
        r[c] = s.solve(A, b); s.free_memory(everything=True)
    return r
def mumps(A, b):
    C = A.tocoo()
    with open(TMP + ".in", "wb") as f:
        np.array([A.shape[0], C.nnz], np.int32).tofile(f); (C.row + 1).astype(np.int32).tofile(f); (C.col + 1).astype(np.int32).tofile(f)
        C.data.astype(float).tofile(f); np.asarray(b, float).tofile(f)
    subprocess.run([exe, TMP + ".in", TMP + ".out"], check=True)
    X = np.fromfile(TMP + ".out").reshape(4096, -1)
    return dict(zip(itertools.product((0, 1), repeat=12), X))
def useful(e, exact):
    """A solution with more than 100 % error is useless; it counts like the zero vector, with the error 1."""
    return e if np.max(np.abs(e)) <= 1 else -exact / np.max(np.abs(exact))
OPT = {"PARDISO": ["refinement", "limit for small pivots", "scaling", "matching", "ordering", "factorisation"],
       "MUMPS": ["refinement", "pivoting", "small pivots", "scaling", "matching", "precision", "residual", "ordering",
                 "solution", "zero pivots", "transpose", "dropping"]}
res = {}
for name, A in matrices.read(folder):
    if len(sys.argv) > 3 and name not in sys.argv[3:]: continue
    b, exact = matrices.rhs(A), matrices.solution(A)
    for prog, fun in (("PARDISO", pardiso), ("MUMPS", mumps)):
        if os.environ.get("ONLY", prog) != prog: continue
        k = len(OPT[prog]); keep = os.path.join(os.environ.get("KEEP", ""), prog + "-" + name + ".npy")      # KEEP: folder for the solutions
        if "KEEP" in os.environ and os.path.exists(keep): X = dict(zip(itertools.product((0, 1), repeat=k), np.load(keep)))
        else:
            X = fun(A, b)
            if "KEEP" in os.environ: np.save(keep, np.array([X[c] for c in itertools.product((0, 1), repeat=k)]))
        X = {c: x if np.all(np.isfinite(x)) else np.zeros(len(b)) for c, x in X.items()}      # a failed run gives zeros
        for measure, err in (("backward", {c: matrices.residual(A, x, b) for c, x in X.items()}),
                             ("forward", {c: useful((x - exact) / np.max(np.abs(exact)), exact) for c, x in X.items()})):
            s = analyse.summary(err, (2,) * k, 1.1e-14); s["n"] = A.shape[0]; s["nonzeros"] = int(A.nnz)
            s["failed runs"] = sum(not np.any(x) for x in X.values())
            s["errors"] = {"".join(map(str, c)): analyse.norm(e) for c, e in err.items()}
            res[prog + ", " + name + ", " + measure] = s; analyse.show(prog + " " + name + " " + measure, s); sys.stdout.flush()
    json.dump({"options": OPT, "cases": res}, open(out, "w"), indent=1)
