"""Test of the bound with the smallest number of runs (theorem on the least number of runs) for the linear solvers, with c = 2 and lists for pairs and
triples of options.  The errors of the listed settings are used as numbers.  Second part: do all settings of a case have an error below 1e-6?  The answer of
the lists is compared with those of random settings and of the last run, in 500 random orders of the options.
usage: python3 solver/least.py OUT/all.json"""
import sys, os, json, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, analyse as A
ROWS = {(6, 3): [0, 63, 7, 25, 42, 52, 11, 22, 28, 37, 50, 45],                                                    # replaced below if it is not a covering array
        (12, 3): [0, 1882, 1223, 629, 683, 287, 492, 2209, 3878, 3026, 2399, 1457, 3740, 3194, 3913]}
def covers(L, t): return all(len({tuple(r) for r in L[:, list(j)]}) == 2 ** t for j in itertools.combinations(range(L.shape[1]), t))
def search(k, t, n):
    """Random search for a list of n settings with the base setting."""
    rng = np.random.default_rng(1); J = np.array(list(itertools.combinations(range(k), t))); W = 1 << np.arange(t)
    while True:
        need = np.ones((len(J), 2 ** t), bool); need[:, 0] = False; rows = [np.zeros(k, int)]
        while need.any():
            C = rng.integers(0, 2, (400, k)); r = C[np.argmax(need[np.arange(len(J)), (C[:, J] * W).sum(-1)].sum(1))]
            rows.append(r); need[np.arange(len(J)), (r[J] * W).sum(-1)] = False
        if len(rows) <= n: return np.array(rows)
L = {(k, 2): np.array(A.array2(k)) for k in (6, 12)}
for (k, t), v in ROWS.items():
    L[k, t] = np.array([[r >> i & 1 for i in range(k)] for r in v])
    if not covers(L[k, t], t): L[k, t] = search(k, t, len(v))
assert all(covers(v, t) for (k, t), v in L.items()); print("settings in the lists:", {q: len(v) for q, v in L.items()})
J = json.load(open(sys.argv[1])); T = {}; Q = {}
for s in ("cases", "new"):
    for c in J[s]:
        e = c.get("errors")
        if c["software"] not in ("PARDISO", "MUMPS") or not e: continue
        k = len(next(iter(e))); size = np.array([e[q] for q in sorted(e)]).reshape((2,) * k); f = size.ravel(); on = f > c["floor"]; I = np.indices(size.shape).reshape(k, -1).T
        for t in (2, 3):
            R = L[k, t]; v = np.array([size[tuple(a)] for a in R]); m = np.array([v[R[:, i] == 1].max() for i in range(k)]); B = f[0] + np.where(I == 1, m, 0).max(1)
            q = (f[on] / B[on]).max() if on.any() else 0; T.setdefault((s, c["software"], c["measure"], t), []).append((on.any(), q > 2))
        rng = np.random.default_rng(5); good = (f < 1e-6).all(); w = dict.fromkeys(("pairs", "triples", "random, as pairs", "random, as triples"), 0.0)
        for _ in range(500):
            p = rng.permutation(k)
            for t, name in ((2, "pairs"), (3, "triples")):
                w[name] += (max(size[tuple(a)] for a in L[k, t][:, p]) < 1e-6) != good; n = len(L[k, t])
                w["random, as " + name] += (max([f[0]] + [size[tuple(a)] for a in rng.integers(0, 2, (n - 1, k))]) < 1e-6) != good
        r = Q.setdefault(c["software"], []); r.append([good, (f[-1] < 1e-6) != good] + [v / 500 for v in w.values()])
for q, v in T.items(): print(*q, "cases", len(v), "can fail", sum(a for a, _ in v), "bound fails", sum(b for _, b in v))
for p, v in Q.items(): v = np.array(v, float); print(p, "cases", len(v), "all accurate", int(v[:, 0].sum()), "wrong answers: last run", int(v[:, 1].sum()), "averages:", dict(zip(w, v[:, 2:].sum(0).round(2))))
