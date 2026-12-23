"""Options that act together treated as one option: figures measured from the base setting alone."""
import itertools, numpy as np
from analyse import norm
def grouped(err, levels, groups):
    """err over the original settings -> err over grouped settings (one level per combination)."""
    combos = [list(itertools.product(*[range(levels[i]) for i in g])) for g in groups]
    out = {}
    for t in itertools.product(*[range(len(c)) for c in combos]):
        a = [0] * len(levels)
        for g, c, q in zip(groups, combos, t):
            for i, v in zip(g, c[q]): a[i] = v
        out[t] = err[tuple(a)]
    return out, tuple(len(c) for c in combos)
def scan(err, levels):
    """For every set of options treated as one: largest ratio of the error to the sum of the figures measured alone."""
    k = len(levels); out = {}
    for r in range(2, k + 1):
        for g in itertools.combinations(range(k), r):
            e, l = grouped(err, levels, [g] + [(i,) for i in range(k) if i not in g])
            z = e[(0,) * len(l)]; b = norm(z)
            one = {(i, v): norm(e[tuple(v if j == i else 0 for j in range(len(l)))] - z) for i in range(len(l)) for v in range(l[i])}
            bound = {a: b + sum(one[i, v] for i, v in enumerate(a)) for a in e}
            out["+".join(map(str, g))] = max(norm(e[a]) / bound[a] if bound[a] else (1.0 if norm(e[a]) == 0 else float("inf")) for a in e)
    return out
