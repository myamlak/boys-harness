"""Numbers with protective options, found from short tests alone.
Step 1: run the combined test for all options.  Step 2: H = smallest-loss set of options that contains a member of every inaccurate run.
Step 3: repeat the combined test with H at its base values; if an inaccurate run appears, enlarge H and repeat.
Numbers: members of H get the largest change seen in any run, the free options the largest effect found in step 3."""
import itertools
import numpy as np, analyse as A

def choose(bad, ok, k):
    """Set H (bit mask) that meets every inaccurate run and keeps as many accurate runs as possible; ties: fewer options."""
    best = None
    for H in range(2 ** k):
        if np.all(bad & H):
            key = (int(np.sum((ok & H) == 0)) , -bin(H).count("1"))
            if best is None or key > best[0]: best = (key, H)
    return best[1]

def visited(k, free, settings):
    """All runs of a test on the free options, as tuples over all k options."""
    out = set()
    for c in settings:
        for q in [None] + list(range(len(free))):
            a = [0] * k
            for j, i in enumerate(free): a[i] = c[j] ^ (j == q)
            out.add(tuple(a))
    return out

def protected(F, size, k, tol, floor=0.0, rule=None):
    rule = rule or A.RULES["combined"]; e0 = float(size.flat[0]); bit = lambda a: sum(v << i for i, v in enumerate(a)); H = 0; seen = set()
    while True:
        free = [i for i in range(k) if not H >> i & 1]; lev = (2,) * len(free); S = rule(lev) if len(free) > 1 else A.every(lev)
        new = visited(k, free, S); seen |= new
        if all(size[a] < tol for a in new): break
        L = sorted(seen); m = np.array([bit(a) for a in L]); b = np.array([size[a] >= tol for a in L])
        H = choose(m[b], m[~b], k)
    cut = lambda i: tuple(0 if H >> j & 1 else slice(None) for j in range(k) if j != i)
    fig = A.measured({(q, 1): F[i, 1][cut(i)] for q, i in enumerate(free)}, S) if free else {}
    top = max(float(size[a]) for a in seen) + e0
    num = {(i, 1): top for i in range(k)}; num.update({(free[q], 1): v for (q, _), v in fig.items()})
    B = A.sums(num, (2,) * k, e0); acc = size < tol; conf = B < tol
    return dict(kept=[i for i in range(k) if H >> i & 1], runs=len(seen), numbers=[num[i, 1] for i in range(k)], accurate=int(acc.sum()), confirmed=int((acc & conf).sum()),
                wrong=int((conf & ~acc).sum()), exceeded=A.exceeded(size, B, floor))

def limit(size, k, tol):
    """Limit of the theorem on the choice of numbers: the settings with an error above base + n (tol - base), n = number of switched options, must be met by H;
    largest number of accurate settings that avoid such a set H, and H."""
    A01 = np.array(list(itertools.product((0, 1), repeat=k))); I = A01 @ (1 << np.arange(k)); s = size.ravel(); b = s > s[0] + A01.sum(1) * (tol - s[0]) * (1 + 1e-12); ok = s < tol; best = (0, 0)
    if not b.any(): return int(ok.sum()), 0
    for H in range(1, 2 ** k):
        if np.all(I[b] & H): best = max(best, (int(np.sum((I[ok] & H) == 0)), H))
    return best

def optimum(size, k, tol):
    """Largest number of accurate settings that any admissible numbers confirm (mixed-integer program, for few options)."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    I = np.array(list(itertools.product((0, 1), repeat=k)), float); s = size.ravel() / tol; e0 = s[0]; ok = np.flatnonzero(s < 1); n = len(ok); cap = k + 1.0
    # an error above cap needs an option with a number above tol, which can be raised to any size without changing what is confirmed
    A1 = np.hstack([I, np.zeros((len(I), n))]); big = k * cap
    A2 = np.hstack([I[ok], big * np.eye(n)])
    r = milp(np.r_[np.zeros(k), -np.ones(n)], constraints=[LinearConstraint(A1, np.minimum(s, cap) - e0, np.inf), LinearConstraint(A2, -np.inf, 1 - e0 + big - 1e-7)],
             integrality=np.r_[np.zeros(k), np.ones(n)], bounds=Bounds(np.zeros(k + n), np.r_[np.full(k, cap), np.ones(n)]), options=dict(time_limit=60, mip_rel_gap=0))
    return int(round(-r.fun)), bool(r.success)
