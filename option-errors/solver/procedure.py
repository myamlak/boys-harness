"""Protective options and numbers found from short tests, for every linear system, compared with the limit of the theorem.
usage: KEEP=FOLDER [TOL=1e-6] python3 procedure.py MATRICES OUT.json PROGRAM [NAME ...]     (FOLDER holds the solutions stored by run.py)"""
import itertools, json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "..")]
import analyse as A, matrices, protective
folder, out, prog = sys.argv[1:4]; k = {"MUMPS": 12, "PARDISO": 6}[prog]; tol = float(os.environ.get("TOL", "1e-6")); res = []
for name, M in matrices.read(folder):
    f = os.path.join(os.environ["KEEP"], prog + "-" + name + ".npy")
    if (len(sys.argv) > 4 and name not in sys.argv[4:]) or not os.path.exists(f): continue
    ex, b = matrices.solution(M), matrices.rhs(M); X = np.load(f); X[~np.isfinite(X).all(1)] = 0
    for measure in ("backward", "forward"):
        if measure == "backward": E = [matrices.residual(M, x, b) for x in X]
        else:
            E = (X - ex) / np.abs(ex).max(); E[np.abs(E).max(1) > 1] = -ex / np.abs(ex).max()
        F, size = A.effects(dict(zip(itertools.product((0, 1), repeat=k), E)), (2,) * k); e0 = float(size.flat[0])
        if e0 >= tol: print("left out, base setting not accurate:", prog, name, measure); continue
        r = protective.protected(F, size, k, tol, 1.1e-14); n, h = protective.limit(size, k, tol)
        B = A.sums(A.measured(F, A.RULES["combined"]((2,) * k)), (2,) * k, e0)
        r.update(program=prog, name=name, measure=measure, limit=n, limit_kept=[i for i in range(k) if h >> i & 1], plain=int((B < tol).sum())); res.append(r)
        if k < 8: r["optimum"], r["proved"] = protective.optimum(size, k, tol)
        print(prog, name, measure, {q: r[q] for q in ("accurate", "plain", "confirmed", "limit", "kept", "runs", "wrong")}, flush=True)
json.dump(res, open(out, "w"), indent=1)
