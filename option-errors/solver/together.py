"""The list procedure (triples) for one list of protective options for many systems: all matrices of the first set, each of them left out in turn, and the
same with both sets, leaving out both forms of a matrix.  Also the size of the errors of inaccurate settings that were accepted, the influence of the
choice between equally good sets of options, and a last check with 100 random accepted settings.
usage: python3 solver/together.py OUT/all.json OUT/together.json"""
import json, os, sys
import numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import lists
from multiprocessing import Pool
J = json.load(open(sys.argv[1])); TOL = 1e-6; REP = 200
def table(c):
    e = c["errors"]; k = len(next(iter(e))); s = np.zeros(2 ** k)
    for q, v in e.items(): s[sum(int(x) << i for i, x in enumerate(q))] = v
    return s
def choose(bad, ok, k, rng):
    """Among the sets with an option of every inaccurate run: most accurate runs accepted, then fewest options, then at random (rng) or the first."""
    H = np.arange(2 ** k); H = H[((H[:, None] & np.unique(bad)) != 0).all(1)]; n = ((H[:, None] & ok) == 0).sum(1); H = H[n == n.max()]
    b = np.array([bin(h).count("1") for h in H]); H = H[b == b.min()]; return int(H[0] if rng is None else rng.choice(H))
def search(size, k, P, rng=None, check=0, draw=None):
    seen = {0}; H = 0
    while True:
        while True:
            new = {int(a) & ~H for a in P}; seen |= new
            if all(size[a] <= TOL for a in new): break
            m = np.array(sorted(seen)); bad = size[m] > TOL; H = choose(m[bad], m[~bad], k, rng)
        if not check: return H, len(seen)
        a = np.arange(2 ** k); free = a[(a & H) == 0]; free = free[~np.isin(free, sorted(seen))]; new = draw.permutation(free)[:check]; seen |= set(map(int, new))
        if (size[new] <= TOL).all(): return H, len(seen)
        m = np.array(sorted(seen)); bad = size[m] > TOL; H = choose(m[bad], m[~bad], k, rng)
def rate(size, H):
    a = np.arange(len(size)); s = size[(a & H) == 0]; return int((s <= TOL).sum()), int((s > TOL).sum())
def many(job):
    """Averages over orders of the options for the size table s, applied to the table t."""
    s, t, mode = job; k = int(np.log2(len(s))); L = lists.L[k, 3]; w = 1 << np.arange(k); g = np.random.default_rng(1); q = np.random.default_rng(2); R = []; big = []; D = {}
    for _ in range(REP):
        P = L[:, g.permutation(k)] @ w; H, n = search(s, k, P, q if mode == "random" else None, 100 if mode == "check" else 0, q); a = np.arange(2 ** k); v = t[(a & H) == 0]
        R.append([*rate(t, H), n, bin(H).count("1")]); big += list(v[v > TOL]); h = tuple(i + 1 for i in range(k) if H >> i & 1); D[h] = D.get(h, 0) + 1
    R = np.array(R, float); big = np.array(big); top = max(D, key=D.get)
    return dict(accurate=int((t <= TOL).sum()), accepted=R[:, 0].mean(), share=float((R[:, 1] > 0).mean()), wrong=R[:, 1].mean(), runs=R[:, 2].mean(), options=R[:, 3].mean(), common=[top, D[top]],
        errors=dict(count=len(big), median=float(np.median(big)), above10=float((big > 10 * TOL).mean()), above100=float((big > .01).mean()), max=float(big.max())) if len(big) else None, all=big.tolist() if mode != "random" else [])
if __name__ == "__main__":
    out = {}; jobs = []; keys = []
    base = lambda n: n.replace("_scaled", "").replace(" (scaled)", "").replace(", scaled", "")
    for p in ("PARDISO", "MUMPS"):
        for m in ("backward", "forward"):
            S = {n: {c["name"]: table(c) for c in J[s] if c["software"] == p and c["measure"] == m and c["errors"]} for n, s in (("first", "cases"), ("new", "new"))}
            S = {n: {a: b for a, b in d.items() if b[0] <= TOL and "unit_square" not in a} for n, d in S.items()}; T = S["first"]; U = {**T, **S["new"]}
            for name, d in S.items():
                for a, b in d.items():
                    for mode in ("first", "random", "check"): keys.append((p, m, "single", name, a, mode)); jobs.append((b, b, mode))
            for mode in ("first", "random", "check"):
                for name, d in (("first", T), ("both", U)):
                    j = np.max(list(d.values()), 0); keys.append((p, m, "together", name, "", mode)); jobs.append((j, j, mode))
                    for a in d: r = np.max([b for c, b in d.items() if base(c) != base(a)], 0); keys.append((p, m, "left out", name, a, mode)); jobs.append((r, d[a], mode))
    with Pool(4) as pool: R = pool.map(many, jobs, chunksize=1)
    res = [dict(zip(("program", "measure", "kind", "set", "name", "tie"), q), **r) for q, r in zip(keys, R)]
    for mode in ("first", "random", "check"):
        for p in ("PARDISO", "MUMPS"):
            for m in ("backward", "forward"):
                for kind, s in (("single", "first"), ("single", "new"), ("together", "first"), ("left out", "first"), ("together", "both"), ("left out", "both")):
                    L = [r for r in res if (r["program"], r["measure"], r["kind"], r["set"], r["tie"]) == (p, m, kind, s, mode)]; E = np.concatenate([r["all"] for r in L]) if L else np.array([])
                    print(mode, p, m, kind, s, "n", len(L), "accepted %.1f%% share %.3f wrong/accepted %.4f runs %.0f options %.1f" % (100 * np.mean([r["accepted"] / r["accurate"] for r in L]), np.mean([r["share"] for r in L]), sum(r["wrong"] for r in L) / sum(r["wrong"] + r["accepted"] for r in L), np.mean([r["runs"] for r in L]), np.mean([r["options"] for r in L])),
                        "sizes: median %.1e >10tau %.2f >1e-2 %.3f max %.1e" % (np.median(E), (E > 1e-5).mean(), (E > .01).mean(), E.max()) if len(E) else "", [(r["accurate"], r["accepted"], r["common"]) for r in L] if kind == "together" else "", [(r["name"], round(r["share"], 2)) for r in L if r["share"] > .02] if kind == "left out" else "")
    for r in res: r.pop("all")
    json.dump(res, open(sys.argv[2], "w"), indent=1)
