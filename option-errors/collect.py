"""Collects the results of all tests in OUT/all.json.  usage: python3 collect.py OUT"""
import glob, json, sys
import numpy as np
F = sys.argv[1]; cases = []; skipped = []
RULES = ["alone", "both ends", "pairs", "pairs+ends", "covering", "combined", "all"]
def add(software, name, measure, s, to=cases, **more):
    to.append(dict(software=software, name=name, measure=measure, base=s["base"], worst=s["worst"], settings=s["settings"], floor=s["floor"],
                      trigger=list(s["trigger"].values()), draws={q: s[q] for q in ("numberings", "combined numberings", "random", "random, long") if q in s},
                      **{q: {r: s[r][q] for r in RULES} for q in ("exceeded", "ratio", "path", "full sum", "too large", "runs", "figures")}, **more))
for cc in ("gcc", "clang"):
    for name, s in json.load(open(F + "/%s.json" % cc))["cases"].items(): add({"gcc": "GCC", "clang": "Clang"}[cc], name, "", s, group=s["one group"])
if glob.glob(F + "/gcc-more.json"):
    for name, s in json.load(open(F + "/gcc-more.json"))["cases"].items(): add("GCC, ten flags", name, "", s)
S = {}
for f in glob.glob(F + "/solver-*.json"): S.update(json.load(open(f))["cases"])
for prog in ("PARDISO", "MUMPS"):
    for measure in ("backward", "forward"):
        for key in sorted(S, key=str.lower):
            p, m, e = key.split(", ")
            if (p, e) != (prog, measure): continue
            if S["%s, %s, backward" % (p, m)]["base"] > 1e-2: skipped.append(key); continue
            add(prog, m, measure, S[key], rows=S[key]["n"], failed=S[key]["failed runs"], errors=S[key]["errors"])
for f in sorted(glob.glob(F + "/chem-*.json")):
    for name, s in json.load(open(f))["cases"].items(): add("PySCF", name, "", s, energies=s["energies"])
for name, s in json.load(open(F + "/boys.json"))["cases"].items(): add("boys", name, "", s, group=s["one group"], joint=s["joint"])
new = []                                   # second set of systems; unit_square is singular
S = {}
for f in glob.glob(F + "/new-*.json"): S.update(json.load(open(f))["cases"])
for prog in ("PARDISO", "MUMPS"):
    for measure in ("backward", "forward"):
        for key in sorted(S, key=str.lower):
            p, m, e = key.split(", ")
            if (p, e) != (prog, measure): continue
            if S["%s, %s, forward" % (p, m)]["base"] > 1e-2: skipped.append(key); continue
            add(prog, m, measure, S[key], new, rows=S[key]["n"], failed=S[key]["failed runs"], errors=S[key]["errors"])
protect = [dict(r, set=s) for s in ("first", "new") for f in sorted(glob.glob(F + "/protective-%s*.json" % s)) for r in json.load(open(f)) if r["name"][:11] != "unit_square"]
json.dump({"cases": cases, "new": new, "protect": protect, "left out": skipped}, open(F + "/all.json", "w"), indent=1)
print("left out:", skipped)
for sw in dict.fromkeys((c["software"], c["measure"]) for c in cases):
    C = [c for c in cases if (c["software"], c["measure"]) == sw]
    print("\n%s %s: %d cases, runs %s" % (*sw, len(C), C[0]["runs"]))
    for r in RULES:
        q = [c["exceeded"][r] for c in C]; p = [c["path"][r] for c in C]; o = [c["full sum"][r] / c["worst"] for c in C if c["worst"]]; t = np.array([c["too large"][r] for c in C if c["too large"][r]])
        print("  %-10s >2: %2d  >10: %2d  largest %.3g   c>2: %2d largest %.3g" % (r, *(sum(x > t for x in q) for t in (2, 10)), max(q), sum(x > 2 for x in p), max(p)),
              "  sum/worst median %.2g max %.2g" % (np.median(o), max(o)), "  too large, medians over cases of 50, 90, 100 %%: %.2g %.2g %.2g" % tuple(np.median(t, axis=0)))
    if "random" in C[0]["draws"]: print("   mean number of cases >2 and >10 over draws:", {q: tuple(round(float(np.sum(np.mean(np.array([c["draws"][q] for c in C]) > t, axis=1))), 2) for t in (2, 10)) for q in C[0]["draws"]})
    t = [d for c in C for d in c["trigger"]]; print("   triggered by 0,1,2,3,4+ others:", [sum(d == j for d in t) for j in range(4)] + [sum(d > 3 for d in t)])
bad = [(c["software"], c["name"], c["measure"], r, c["exceeded"][r], c["path"][r]) for c in cases for r in RULES if c["exceeded"][r] > 2]
print("\ncondition of the theorem: cases and tests", len(cases) * 6, "failures", len(bad), "smallest c in a failure", min(b[5] for b in bad), "c > 2 without failure", sum(c["path"][r] > 2 >= c["exceeded"][r] for c in cases for r in RULES))
