"""Median ratio of the sum to the error over all settings, for the codes damaged by GCC: single options, and the three flags as one option."""
import json, itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, group
from analyse import *
F = sys.argv[1]; z = np.load(F + "/gcc.npz"); C = json.load(open(F + "/gcc.json"))["cases"]; one = []; grp = []
for f, s in C.items():
    if s["alone"]["exceeded"] <= 2: continue
    err = {a: z[f.replace(" ", "_") + "|" + "".join(map(str, a))] for a in every((2,) * 6)}
    for out, G in ((one, [(i,) for i in range(6)]), (grp, [(0, 1, 2), (3,), (4,), (5,)])):
        e, l = group.grouped(err, (2,) * 6, G); E, size = effects(e, l); B = sums(measured(E, every(l)), l, float(size[(0,) * len(l)]))
        out.append(float(np.median((B / size)[size > 0])))
json.dump({"codes": len(one), "single": float(np.median(one)), "group": float(np.median(grp)), "all": [one, grp]}, open(F + "/group.json", "w"), indent=1)
print(len(one), "codes, median ratio", np.median(one), "with the group", np.median(grp), sorted(grp))
