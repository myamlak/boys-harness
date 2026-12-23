import itertools, json, os, subprocess, sys
import mpmath as mp, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import analyse, group
exe, out = sys.argv[1:3]
mp.mp.dps = 40
rng = np.random.default_rng(3)
x = np.sort(np.float32(rng.uniform(0.01, 31, 1500)).astype(float)); x.tofile("/tmp/oe-bx.bin")
def ladder(v):
    v = mp.mpf(float(v)); e = mp.exp(-v)
    s = t = mp.mpf(1) / 65; j = 0
    while t > mp.mpf(10) ** -38 * s: j += 1; t *= 2 * v / (65 + 2 * j); s += t
    F = [e * s]
    for n in range(31, -1, -1): F.append((2 * v * F[-1] + e) / (2 * n + 1))
    return F[::-1]
R = [ladder(v) for v in x]
hi = np.array([[float(f) for f in r] for r in R]); lo = np.array([[float(f - mp.mpf(float(f))) for f in r] for r in R])
subprocess.run([exe, "/tmp/oe-bx.bin", "/tmp/oe-b64.bin", "/tmp/oe-b32.bin"], check=True)
lev = (2, 2, 2, 3, 3, 2)
S = list(itertools.product(*map(range, lev)))
D = np.fromfile("/tmp/oe-b64.bin").reshape(144, len(x), 33); F = np.fromfile("/tmp/oe-b32.bin", np.float32).reshape(144, len(x), 33).astype(float)
OPT = ["fit family", "summation", "packing", "partition", "division", "exponential"]; res = {}
for lane, Y in (("double", D), ("single", F)):
    err = {s: (((Y[i] - hi) - lo) / hi[:, :1]) for i, s in enumerate(S)}
    for name, m in (("x < 11.9", x < 11.899848152108484), ("11.9 <= x < 31", x >= 11.899848152108484)):
        cut = {q: e[m].ravel() for q, e in err.items()}
        s = analyse.summary(cut, lev, 1.1e-14 if lane == "double" else 6e-6); s["one group"] = group.scan(cut, lev); s["errors"] = {"".join(map(str, q)): analyse.norm(e) for q, e in cut.items()}; res[lane + ", " + name] = s; analyse.show(lane + " " + name, s)
        print("    alone", ["%.1e" % v for v in s["alone"]["figures"].values()]); print("    all  ", ["%.1e" % v for v in s["all"]["figures"].values()])
        # fit family and partition treated as one option: joint effects over all settings of the others
        e2, l2 = group.grouped(cut, lev, [(0, 3), (1,), (2,), (4,), (5,)])
        G, _ = analyse.effects(e2, l2)
        s["joint"] = {str(f): v for f, v in analyse.measured(G, analyse.every(l2)).items()}
        s["joint alone"] = {str(f): v for f, v in analyse.measured(G, analyse.base(l2)).items()}
json.dump({"options": OPT, "cases": res}, open(out, "w"), indent=1)
