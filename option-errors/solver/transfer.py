"""Do numbers found with some matrices hold for others?  All matrices of the first set as one collection, each matrix left out in turn, and the
additional systems; the same with both sets as one collection, leaving out both forms of a matrix; random settings in place of the covering lists; ordered numbers.
usage: python3 transfer.py KEEP1 MATRICES1 KEEP2 MATRICES2 PROGRAM OUT.json"""
import itertools, json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "..")]
import analyse as A, matrices, protective as P
k1, m1, k2, m2, prog, out = sys.argv[1:7]; k = {"MUMPS": 12, "PARDISO": 6}[prog]; res = {}
def load(folder, keep):
    D = {}
    for name, M in matrices.read(folder):
        f = os.path.join(keep, prog + "-" + name + ".npy")
        if not os.path.exists(f): continue
        ex, b = matrices.solution(M), matrices.rhs(M); X = np.load(f); X[~np.isfinite(X).all(1)] = 0
        for measure in ("backward", "forward"):
            if measure == "backward": E = [matrices.residual(M, x, b) for x in X]
            else:
                E = (X - ex) / np.abs(ex).max(); E[np.abs(E).max(1) > 1] = -ex / np.abs(ex).max()
            D[name, measure] = A.effects(dict(zip(itertools.product((0, 1), repeat=k), E)), (2,) * k)
    return D
D1, D2 = load(m1, k1), {q: v for q, v in load(m2, k2).items() if q[0][:11] != "unit_square"}   # unit_square is singular
def join(L):
    """The collection of several problems as one result, measured by the largest error."""
    return {q: np.max([F[q] for F, _ in L], axis=0) for q in L[0][0]}, np.max([s for _, s in L], axis=0)
def check(num, e0, size, tol):
    B = A.sums({(i, 1): v for i, v in enumerate(num)}, (2,) * k, max(e0, float(size.flat[0]))); ok = size < tol
    return dict(accurate=int(ok.sum()), confirmed=int((ok & (B < tol)).sum()), wrong=int((~ok & (B < tol)).sum()), exceeded=A.exceeded(size, B, 1.1e-14))
for tol in (1e-6, 1e-3):
    for measure in ("backward", "forward"):
        good = lambda D: {n: v for (n, m), v in D.items() if m == measure and v[1].flat[0] < tol}
        T, N = good(D1), good(D2); key = "%s %g" % (measure, tol); r = res[key] = {}
        F, s = join(list(T.values())); q = P.protected(F, s, k, tol, 1.1e-14); lim = P.limit(s, k, tol)
        r["collection"] = dict(q, matrices=len(T), limit=lim[0], limit_kept=[i for i in range(k) if lim[1] >> i & 1], plain=int((A.sums(A.measured(F, A.RULES["combined"]((2,) * k)), (2,) * k, float(s.flat[0])) < tol).sum()))
        for rule in ("alone", "both ends", "pairs+ends", "covering", "combined"): r["collection"][rule] = A.exceeded(s, A.sums(A.measured(F, A.RULES[rule]((2,) * k)), (2,) * k, float(s.flat[0])), 1.1e-14)
        r["on additional"] = {n: check(q["numbers"], float(s.flat[0]), v[1], tol) for n, v in N.items()}
        r["left out"] = {}
        for n in T:
            F, s = join([v for m, v in T.items() if m != n]); q = P.protected(F, s, k, tol, 1.1e-14)
            fig = A.measured(F, A.RULES["combined"]((2,) * k))
            r["left out"][n] = dict(check(q["numbers"], float(s.flat[0]), T[n][1], tol), kept=q["kept"], plain=check([fig[i, 1] for i in range(k)], float(s.flat[0]), T[n][1], tol))
        U = {**T, **{"+" + n: v for n, v in N.items()}}; F, s = join(list(U.values())); q = P.protected(F, s, k, tol, 1.1e-14); lim = P.limit(s, k, tol)
        r["both sets"] = dict(q, systems=len(U), limit=lim[0], limit_kept=[i for i in range(k) if lim[1] >> i & 1]); r["left out of both sets"] = {}
        for n in U:
            F, s = join([v for m, v in U.items() if m.replace("_scaled", "") != n.replace("_scaled", "")]); q = P.protected(F, s, k, tol, 1.1e-14)
            r["left out of both sets"][n] = dict(check(q["numbers"], float(s.flat[0]), U[n][1], tol), kept=q["kept"])
        rng = np.random.default_rng(3); r["random"] = {}; r["ordered"] = {}
        for n, (F, s) in {**T, **{"+" + a: v for a, v in N.items()}}.items():
            def rule(lev):
                c = max(1, round(A.runs(lev, A.RULES["combined"](lev)) / (len(lev) + 1)))
                return [(0,) * len(lev)] + [tuple(int(v) for v in rng.integers(0, 2, len(lev))) for _ in range(c - 1)]
            Q = [P.protected(F, s, k, tol, 1.1e-14, rule) for _ in range(20)]; r["random"][n] = [[q["confirmed"], q["wrong"], q["exceeded"], q["runs"], q["accurate"]] for q in Q]
            W = [float(F[i, 1].max()) for i in range(k)]; order = np.argsort(W, kind="stable"); num = {}
            for p, i in enumerate(order):
                later = set(order[p + 1:]); num[i, 1] = float(F[i, 1][tuple(0 if j in later else slice(None) for j in range(k) if j != i)].max())
            r["ordered"][n] = [int((A.sums({(i, 1): W[i] for i in range(k)}, (2,) * k, float(s.flat[0])) < tol).sum()), int((A.sums(num, (2,) * k, float(s.flat[0])) < tol).sum()), int((s < tol).sum())]
json.dump(res, open(out, "w"), indent=1, default=float)
