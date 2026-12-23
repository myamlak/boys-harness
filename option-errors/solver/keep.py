"""The simplest use of protective options: keep them at their base values and change all others freely, without any sum.
First part: the protective options of procedure.py.  Second part: protective options found with the short lists for pairs or triples of options alone
(run the list; choose protective options; run the list for the free options; repeat while a run is inaccurate), averaged over 200 random orders of the
options, and with random settings of the same number.
usage: python3 solver/keep.py OUT/all.json OUT/keep.json"""
import json, os, sys
import numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")]
import lists
from multiprocessing import Pool
J = json.load(open(sys.argv[1])); out = []; REP = 200
def search(size, k, tol, draw):
    """Protective options (bit mask) from the settings of draw() alone, and the number of runs."""
    seen = {0}; H = 0
    while True:
        new = {int(a) & ~H for a in draw()}; seen |= new
        if all(size[a] <= tol for a in new): return H, len(seen)
        m = np.array(sorted(seen)); bad = size[m] > tol; H = choose(m[bad], m[~bad], k)
def choose(bad, ok, k):
    """The same choice as protective.choose, for all sets at once."""
    H = np.arange(2 ** k); good = ((H[:, None] & np.unique(bad)) != 0).all(1); H = H[good]
    n = ((H[:, None] & ok) == 0).sum(1); H = H[n == n.max()]; b = np.array([bin(h).count("1") for h in H]); return int(H[np.argmin(b)])
def limit(size, k, tol):
    """The same limit as protective.limit."""
    a = np.arange(2 ** k); n = np.array([bin(x).count("1") for x in a]); must = a[size > size[0] + n * (tol - size[0]) * (1 + 1e-12)]; ok = a[size <= tol]
    if not len(must): return len(ok)
    best = 0
    for h in a[1:]:
        if (must & h).all(): best = max(best, int(((ok & h) == 0).sum()))
    return best
def rate(size, H, tol):
    a = np.arange(len(size)); free = (a & H) == 0; return int((size[free] <= tol).sum()), int((size[free] > tol).sum())
def case(job):
    c, name = job; res = []
    e = c["errors"]; k = len(next(iter(e))); size = np.zeros(2 ** k)
    for q, v in e.items(): size[sum(int(x) << i for i, x in enumerate(q))] = v
    p = [r for r in J["protect"] if (r["program"], r["measure"], r["name"], r["set"]) == (c["software"], c["measure"], c["name"], name)]
    for tol in (1e-6, 1e-3, 1e-9):
        if size[0] >= tol: continue
        r = dict(program=c["software"], measure=c["measure"], name=c["name"], set=name, tol=tol, accurate=int((size <= tol).sum()), limit=limit(size, k, tol))
        if tol == 1e-6: r["kept"] = rate(size, sum(1 << i for i in p[0]["kept"]), tol)
        rng = np.random.default_rng(1)
        for t, label in ((2, "pairs"), (3, "triples")):
            L = lists.L[k, t]; w = 1 << np.arange(k); R = []; Q = []
            for _ in range(REP):
                P = L[:, rng.permutation(k)] @ w; H, n = search(size, k, tol, lambda: P); R.append([*rate(size, H, tol), n])
                H, n = search(size, k, tol, lambda: rng.integers(0, 2 ** k, len(L) - 1)); Q.append([*rate(size, H, tol), n])
            for q, V in ((label, R), ("random, as " + label, Q)): V = np.array(V, float); r[q] = [V[:, 0].mean(), (V[:, 1] > 0).mean(), V[:, 1].mean(), V[:, 2].mean()]
        res.append(r)
    return res
jobs = [(c, name) for s, name in (("cases", "first"), ("new", "new")) for c in J[s] if c["software"] in ("PARDISO", "MUMPS")]
with Pool(4) as pool: out = [r for v in pool.imap(case, jobs) for r in v]
json.dump(out, open(sys.argv[2], "w"), indent=1)
M = lambda L, f: 100 * np.mean([f(r) / r["accurate"] for r in L])
for tol in (1e-6, 1e-3, 1e-9):
    for s in ("first", "new"):
        for p in ("PARDISO", "MUMPS"):
            for m in ("backward", "forward"):
                L = [r for r in out if (r["program"], r["measure"], r["set"], r["tol"]) == (p, m, s, tol)]
                if not L: continue
                t = "%g %s %s %s: cases %d limit %.1f" % (tol, s, p, m, len(L), M(L, lambda r: r["limit"]))
                if tol == 1e-6: t += " | procedure's options kept: %.1f, cases with inaccurate settings %d" % (M(L, lambda r: r["kept"][0]), sum(r["kept"][1] > 0 for r in L))
                for q in ("pairs", "triples", "random, as pairs", "random, as triples"): t += " | %s: %.1f, share of cases with inaccurate settings %.3f, inaccurate per accepted %.4f, runs %.0f" % (q, M(L, lambda r: r[q][0]), np.mean([r[q][1] for r in L]), sum(r[q][2] for r in L) / sum(r[q][0] + r[q][2] for r in L), np.mean([r[q][3] for r in L]))
                print(t)
