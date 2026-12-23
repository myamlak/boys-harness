"""Rules for adding the errors of options, applied to a complete set of runs.

A case holds the errors err[setting] (arrays over the test inputs) for every setting of the options.
A setting is a tuple of integers; 0 is the base value of an option.  levels holds the number of values of each option.
"""
import itertools
from math import comb
import numpy as np

norm = lambda v: float(np.max(np.abs(v)))
DRAWS = 500                # random numberings of the options, and random lists of settings

def effects(err, levels):
    """F[i, v][others]: size of the change of the result when option i goes from 0 to v; others are the values of the other options."""
    n = np.size(err[(0,) * len(levels)]); E = np.empty(tuple(levels) + (n,))
    for a, e in err.items(): E[a] = e
    F = {}
    for i in range(len(levels)):
        z = np.take(E, 0, axis=i)
        for v in range(1, levels[i]): F[i, v] = np.max(np.abs(np.take(E, v, axis=i) - z), axis=-1)
    return F, np.max(np.abs(E), axis=-1)

def array2(k):
    """Shortest list of settings of k binary options in which any two of them take all four combinations."""
    n = next(n for n in range(4, 40) if comb(n - 1, -(-n // 2)) >= k)
    rows = list(itertools.combinations(range(1, n), -(-n // 2)))[:k]         # rows of each option's ones, never row 0
    return [tuple(int(r in ones) for ones in rows) for r in range(n)]

def base(levels): return [(0,) * len(levels)]
def last(levels): return list(itertools.product(*[range(1, l) for l in levels]))
def single(levels): return base(levels) + [tuple(v if j == i else 0 for j in range(len(levels))) for i in range(len(levels)) for v in range(1, levels[i])]
def pairs_last(levels): return single(levels) + last(levels)
def covering(levels): return array2(len(levels)) if set(levels) == {2} else pairs_last(levels)
def every(levels): return list(itertools.product(*[range(l) for l in levels]))
# settings of the other options in which the effects are measured
RULES = {"alone": base, "both ends": lambda l: base(l) + last(l), "pairs": single, "pairs+ends": pairs_last, "covering": covering,
         "combined": lambda l: pairs_last(l) + covering(l), "all": every}

def runs(levels, settings):
    """Number of different settings that a test runs."""
    q = set(base(levels))
    for i, l in enumerate(levels):
        for v in range(l):
            for c in settings: q.add(c[:i] + (v,) + c[i + 1:])
    return len(q)

def measured(F, settings):
    """Largest effect found in the given settings."""
    S = np.array(settings); out = {}
    for (i, v), f in F.items(): out[i, v] = float(np.max(f[tuple(np.delete(S, i, axis=1).T)]))
    return out

def sums(fig, levels, e0):
    """Error of the base setting plus the measured effects of the switched options, for every setting."""
    B = np.full(tuple(levels), e0)
    for i, l in enumerate(levels):
        w = np.array([0.0] + [fig[i, v] for v in range(1, l)]); B = B + w.reshape([-1 if j == i else 1 for j in range(len(levels))])
    return B

def ratio(size, B):
    with np.errstate(divide="ignore", invalid="ignore"): q = size / B
    return np.where(B > 0, q, np.where(size > 0, np.inf, 1.0))

def exceeded(size, B, floor):
    """Largest factor by which the error of a setting exceeds its sum, among the errors above floor."""
    q = ratio(size, B)[size > floor]
    return max(1.0, float(np.max(q))) if q.size else 1.0

def path(F, fig, levels):
    """Smallest c such that every setting can be reached from the base setting by switching one option after another,
    each step having at most c times the measured effect of its option."""
    need = {}
    for a in every(levels):
        on = [i for i, v in enumerate(a) if v]
        if not on: need[a] = 0.0; continue
        best = np.inf
        for i in on:
            f = F[i, a[i]][a[:i] + a[i + 1:]]; m = fig[i, a[i]]
            best = min(best, max(need[a[:i] + (0,) + a[i + 1:]], f / m if m else (0.0 if f == 0 else np.inf)))
        need[a] = best
    return max(need.values())

def trigger(F, levels, factor=10.0):
    """For every option the smallest number of other options whose values alone bring about its largest effect:
    whenever they have these values, the effect is at least the largest one divided by factor."""
    k = len(levels); out = {}
    for i in range(k):
        need = 0
        for v in range(1, levels[i]):
            f = F[i, v]; top = np.max(f) / factor
            found = lambda J: np.max(np.min(f, axis=tuple(j for j in range(k - 1) if j not in J))) >= top
            need = max(need, next(d for d in range(k) if any(found(J) for J in itertools.combinations(range(k - 1), d))))
        out[i] = need
    return out

def summary(err, levels, floor=0.0):
    """floor: errors below it are at the level of rounding and do not count as failures."""
    F, size = effects(err, levels); z = (0,) * len(levels); e0 = float(size[z]); rng = np.random.default_rng(5)
    worst = np.unravel_index(np.argmax(size), size.shape)
    out = {"base": e0, "worst": float(np.max(size)), "worst setting": [int(v) for v in worst], "settings": size.size, "floor": floor, "trigger": trigger(F, levels)}
    big = size > max(floor, 0)
    for name, rule in RULES.items():
        S = rule(levels); fig = measured(F, S); B = sums(fig, levels, e0); q = ratio(size, B)
        over = 1 / q[(size > 0) & (np.indices(size.shape).sum(0) > 0)]
        out[name] = {"ratio": float(np.max(q)), "exceeded": exceeded(size, B, floor), "path": path(F, fig, levels), "full sum": float(np.max(B)), "runs": runs(levels, S),
                     "too large": [float(v) for v in np.percentile(over, (50, 90, 100))] if over.size else None, "figures": {str(p): f for p, f in fig.items()}}
    if set(levels) == {2}:
        k = len(levels); A = np.array(array2(k))
        P = np.array(pairs_last(levels)); out["numberings"] = []; out["combined numberings"] = []
        for _ in range(DRAWS):
            Q = A[:, rng.permutation(k)]
            out["numberings"].append(exceeded(size, sums(measured(F, Q), levels, e0), floor))
            out["combined numberings"].append(exceeded(size, sums(measured(F, np.vstack([P, Q])), levels, e0), floor))
        for name, rule in (("random", "pairs+ends"), ("random, long", "combined")):          # with as many runs as the test named second
            r = max(1, round(out[rule]["runs"] / (k + 1)))
            out[name] = [exceeded(size, sums(measured(F, np.vstack([np.zeros((1, k), int), rng.integers(0, 2, (r - 1, k))])), levels, e0), floor) for _ in range(DRAWS)]
            out[name + " runs"] = r * (k + 1)
    return out

def show(name, s):
    print("%-22s base %.1e worst %.1e | " % (name, s["base"], s["worst"]) + " | ".join("%s %.3g (c %.2g)" % (r, s[r]["exceeded"], s[r]["path"]) for r in RULES)
          + " | trig " + "".join(str(d) for d in s["trigger"].values()) + " | sum/worst %.2g" % (s["all"]["full sum"] / s["worst"])
          + (" | >2 in draws: numberings %.2f combined %.2f random %.2f long %.2f" % tuple(np.mean(np.array(s[q]) > 2) for q in ("numberings", "combined numberings", "random", "random, long")) if "random" in s else ""), flush=True)
