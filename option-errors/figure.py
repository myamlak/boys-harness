"""Figure of the article: largest factor by which the error exceeds the sum.  usage: python3 figure.py OUT/all.json FILE.png"""
import json, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
C = json.load(open(sys.argv[1]))["cases"]
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman"], "font.size": 11, "mathtext.fontset": "stix"})
KEYS = list(dict.fromkeys((c["software"], c["measure"]) for c in C))
fig, ax = plt.subplots(1, 5, figsize=(7.4, 5.1), sharey=True, layout="constrained")
for a, rule, title in zip(ax, ("alone", "both ends", "pairs+ends", "covering", "combined"), ("Individual", "First-last", "Pairs-last", "Covering", "Combined")):
    for y, k in enumerate(KEYS):
        if y % 2 == 0: a.axhspan(y - 0.5, y + 0.5, color="#f3f5f8", lw=0, zorder=0)
        if k[0] == "boys" and rule in ("covering", "combined"): continue
        q = np.array(sorted(c["exceeded"][rule] for c in C if (c["software"], c["measure"]) == k)); q = np.maximum(q, 1); one = int(np.sum(q < 1.05)); q = np.concatenate([[1.0] if one else [], q[q >= 1.05]])
        x = np.log10(q); up = np.zeros(len(q)); placed = []
        for i, v in enumerate(x):                       # marks that would overlap are moved up or down
            for s in [0] + [t * h for h in np.arange(0.08, 0.41, 0.08) for t in (1, -1)]:
                if all(abs(v - w) > 0.75 or abs(s - u) > 0.075 for w, u in placed): break
            placed.append((v, s)); up[i] = s
        a.scatter(q, y + up, s=11, color="#257de0", edgecolor="white", linewidth=0.5, zorder=3, clip_on=False)
        if one: a.annotate(str(one), (1, y), (-5, 0), textcoords="offset points", ha="right", va="center", fontsize=8.5, color="#4a4a4a")
    a.axvline(1, color="#8a8a8a", lw=1, zorder=1)
    a.set(xscale="log", xlim=(2e-4, 1e17), ylim=(len(KEYS) - 0.5, -0.5)); a.set_title(title, fontsize=11, color="#191919")
    a.set_xticks([1, 1e7, 1e14]); a.minorticks_off(); a.grid(axis="x", color="#e4e4e4", lw=0.6); a.set_axisbelow(True)
    for s in ("top", "right", "left"): a.spines[s].set_visible(False)
    a.tick_params(axis="y", length=0)
ax[0].set_yticks(range(len(KEYS)), [("$\\it{boys}$" if k[0] == "boys" else k[0]) + (", " + k[1] if k[1] else "") for k in KEYS])
fig.supxlabel("Largest ratio of the error to the sum", fontsize=11)
fig.savefig(sys.argv[2], dpi=300)
