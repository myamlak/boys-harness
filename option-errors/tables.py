"""Tables of the article and of the supplement from OUT/all.json.  usage: python3 tables.py OUT/all.json FOLDER"""
import json, sys
import numpy as np
J = json.load(open(sys.argv[1])); C = J["cases"]; D = sys.argv[2]
R = ["alone", "both ends", "pairs+ends", "covering"]
def num(x, digits=1):
    if x == 0: return "0"
    if 0.01 <= x < 100: return "%.2g" % x if x < 0.995 else "%.1f" % x
    m, e = ("%.*e" % (digits, x)).split("e"); return r"\(%s\times10^{%d}\)" % (m, int(e))
def fac(x): return "1.0" if x < 1.05 else ("%.1f" % x if x < 100 else num(x))
KEYS = list(dict.fromkeys((c["software"], c["measure"]) for c in C))
label = lambda k: k[0] + (", %s error" % k[1] if k[1] else "")
S = {k: [c for c in C if (c["software"], c["measure"]) == k] for k in KEYS}
def write(name, spec, head, rows): open(D + "/" + name, "w").write("\\begin{tabular}{%s}\n\\toprule\n%s \\\\\n\\midrule\n%s\n\\bottomrule\n\\end{tabular}" % (spec, head, "\n".join(r + r" \\" for r in rows)))
name = lambda k: label(k).replace("boys", r"\emph{boys}")
one = lambda x: "0" if x == 0 else ("%.1f" % x if x >= 0.05 else r"0.0")
def fixed(L, r): return "%d (%d)" % tuple(sum(c["exceeded"][r] > t for c in L) for t in (2, 10))
def drawn(L, q):
    """Expected number of cases, averaged over the draws."""
    if q not in L[0]["draws"]: return "--"
    return "%s (%s)" % tuple(one(sum(np.mean(np.array(c["draws"][q]) > t) for c in L)) for t in (2, 10))
able = lambda c: c["worst"] > c["floor"]                  # an error above the level of rounding exists
def line(title, L): return " & ".join([title.replace(" error", ""), "%d (%d)" % (len(L), sum(map(able, L))), fixed(L, "alone"), fixed(L, "both ends"), fixed(L, "pairs+ends"), drawn(L, "numberings"), drawn(L, "random, long"), drawn(L, "combined numberings") if L[0]["software"] != "boys" else "--"])
N = {k: [c for c in J["new"] if (c["software"], c["measure"]) == k] for k in KEYS if k[0] in ("PARDISO", "MUMPS")}
write("tab-results.tex", "lrrrrrrr", r"Program & Cases & Individual & First-last & Pairs-last & Covering & Random & Combined",
      [line(name(k), L) for k, L in S.items()] + [r"\midrule Additional & & & & & & &"] + [line(name(k), L) for k, L in N.items()])
rows = []
for s, title in (("first", "SuiteSparse"), ("new", "additional")):
    for sw in ("PARDISO", "MUMPS"):
        for m in ("backward", "forward"):
            L = [r for r in J["protect"] if (r["program"], r["measure"], r["set"]) == (sw, m, s) and not r["wrong"]]
            rows.append(" & ".join(["%s, %s error" % (sw, m), title, str(len(L))] + ["%.1f" % np.mean([100 * r[q] / r["accurate"] for r in L]) if q in L[0] else "--" for q in ("plain", "confirmed", "optimum", "limit")] + ["%.0f" % np.mean([r["runs"] for r in L])]))
write("tab-protect.tex", "llrrrrrr", r"Program & Systems & Cases & All free & Procedure & Optimum & Limit & Runs", rows)
rows = []
big = lambda x: "%.1f" % x if x < 100 else "%.0f" % x if x < 1000 else num(x, 0)
for k, L in S.items():
    n = L[0]["runs"]; o = np.array([c["too large"]["combined"] for c in L if c["too large"]["combined"]])
    rows.append(" & ".join([name(k), str(n["combined"]), "{:,}".format(n["all"]), "%.1f" % max(c["path"]["combined"] for c in L),
                            big(np.median([c["full sum"]["combined"] / c["worst"] for c in L if c["worst"]])), big(np.median(o[:, 0])), big(np.median(o[:, 1]))]))
write("tab-size.tex", "lrrrrrr", r"Program & Runs & All settings & Needed \(c\) & At largest error & Median & 90th percentile", rows)
rows = []
for k, L in S.items():
    t = [d for c in L for d in c["trigger"]]
    rows.append(" & ".join([name(k), str(len(t))] + [str(sum(d == j for d in t)) for j in range(4)] + [str(sum(d > 3 for d in t))]))
write("tab-trigger.tex", "lrrrrrr", "Program & Effects & 0 & 1 & 2 & 3 & 4 or more", rows)
out = []
def table(cap, lab, first, L, title, size=False):
    t = "\\begin{table}\n\\caption{%s}\\label{%s}\n\\begin{tabular}{l%s}\n\\toprule\n%s & Base & Largest & Individual & First-last & Pairs-last & Covering \\\\\n\\midrule\n" % (cap, lab, "r" * (7 if size else 6), first + (" & Rows" if size else ""))
    for c in L:
        t += " & ".join([title(c)] + (["{:,}".format(c["rows"])] if size else []) + [num(c["base"]), num(c["worst"])] + ["--" if r[:2] == "co" and c["software"] == "boys" else fac(c["ratio"][r]) for r in R]) + " \\\\\n"
    out.append(t + "\\bottomrule\n\\end{tabular}\n\\end{table}\n")
for sw in ("GCC", "Clang"):
    table("Results for the compiler flags with %s. Base and Largest: relative error of the base setting and largest relative error of all settings. @CAP" % sw, "tab:" + sw, "Function", S[sw, ""], lambda c: c["name"].replace("tgamma", "gamma").replace("lgamma", "log gamma"))
for sw in ("PARDISO", "MUMPS"):
    for m in ("backward", "forward"):
        table("Results for the solver %s, %s error. Base and Largest: error of the base setting and largest error of all settings. @CAP" % (sw, m), "tab:%s%s" % (sw, m), "Matrix", S[sw, m], lambda c: c["name"].replace("_", r"\_"), True)
table("Results for PySCF. Base and Largest: error of the base setting, which is zero by definition, and largest error of all settings, in hartree. @CAP", "tab:pyscf", "Molecule", S["PySCF", ""], lambda c: c["name"])
table("Results for the library \\emph{boys}. Base and Largest: error of the base setting and largest error of all settings, relative to \\(F_0(x)\\). @CAP", "tab:boysall", "Precision and range", S["boys", ""],
      lambda c: c["name"].replace("x < 11.9", r"\(x<11.9\)").replace("11.9 <= x < 31", r"\(11.9\le x<31\)"))
open(D + "/tables-supp.tex", "w").write("\n".join(out).replace("@CAP", "Other columns: largest ratio of an error to its sum for each test."))
out = []
for k, L in N.items():
    table("Results for the solver %s and the additional systems, %s error. The columns are as in Table~\\ref{tab:%s%s}." % (*k, *k), "tab:new%s%s" % k, "System", L, lambda c: c["name"].replace("_scaled", ", scaled").replace("_", r"\_"))
open(D + "/tab-new.tex", "w").write("\n".join(out))
for r in R + ["combined", "all"]: print(r, "over 2, 10:", *(sum(c["exceeded"][r] > t for c in C) for t in (2, 10)), "of", len(C))
