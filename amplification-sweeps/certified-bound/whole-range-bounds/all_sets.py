"""Winners on the three test sets, and the one-bound test with the loser's
largest error over all three.  usage: union.py RESULT_16000 MAIN DENSE HELDOUT"""
import csv, sys
from collections import Counter, defaultdict
import numpy as np, sharp as S
def load(p):
    d = defaultdict(lambda: [[], [], []])
    for r in csv.DictReader(open(p, newline="")):
        if float(r["x"]) >= S.TH0:
            q = d[(("A1", "A2").index(r["band"]), r["method"], int(r["n"]))]
            q[0].append(float(r["t"])); q[1].append(float(r["e"])); q[2].append(float(r["F"]))
    o = {}
    for k, (t, e, F) in d.items():
        t, e, F = map(np.array, (t, e, F))
        for met, w in (("absolute", 1.0), ("relative", 1 / F)): o[(*k, met)] = (np.max(abs(e) * w), np.max(abs(t) * w))
    return o
sets = [load(p) for p in sys.argv[2:]]; keys = {k for k in sets[0]}
uni = {k: tuple(max(s[k][i] for s in sets) for i in (0, 1)) for k in keys}
# winner's range bounds: from the program itself
import range_sharp as Q
from multiprocessing import Pool
with Pool(4) as p: U = Q.merge(p.map(Q.rng, [(b, 4000, k) for b in (0, 1) for k in range(Q.CH)]))
used = {(int(l[1]) - 1, l.split()[1], int(l.split()[2])) for l in open(sys.argv[1]).read().split("== dense")[0].splitlines() if l[:2] in ("B1", "B2")}
def win(s, k): a, b = s[(k[0], "ship", k[2], k[1])][0], s[(k[0], "product", k[2], k[1])][0]; return "ship" if a < b else "product" if b < a else "tie"
allk = [(b, m, n) for b in (0, 1) for m in ("absolute", "relative") for n in range(33) if not (b == 0 and n >= 17)]
for i, nm in ((1, "dense"), (2, "heldout")):
    print("winner differs main vs", nm, [(k, win(sets[0], k), win(sets[i], k)) for k in allk if win(sets[0], k) != win(sets[i], k)])
c = Counter(); P = set(); bad = []
for k in allk:
    w = win(uni, k)
    if w == "tie": c["tie"] += 1; continue
    l = "product" if w == "ship" else "ship"; W, L = uni[(k[0], w, k[2], k[1])], uni[(k[0], l, k[2], k[1])]
    case = "L" if W[1] > L[1] else "E" if W[1] == L[1] else "S"; pr = L[0] * (1 - 1e-13) > U[(k[0], w, k[2], k[1])]
    c[(case, "all")] += 1; c[(case, "proved")] += pr; c[(w, "proved")] += pr
    if pr and k in used and w != win(sets[0], k): bad.append(k)
print("union", dict(c), "proved winners that differ on main", bad)
