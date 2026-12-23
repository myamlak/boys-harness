"""Short lists of settings, with the base setting, in which any t options take all combinations of their values."""
import itertools, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import analyse as A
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
assert all(covers(v, t) for (k, t), v in L.items())
