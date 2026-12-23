import ctypes, glob, itertools, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import mpmath as mp, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import analyse, group
MUSL, QD, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
CC = sys.argv[4] if len(sys.argv) > 4 else "gcc"
CXX = {"gcc": "g++", "clang": "clang++"}[CC]
HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = ["-fno-signed-zeros", "-fno-trapping-math", "-fassociative-math", "-freciprocal-math",
         "-ffinite-math-only", "-ffp-contract=fast"]
MORE = os.environ.get("MORE") == "1"        # ten options in place of six
if MORE: FLAGS += ["-O3", "-fno-math-errno", "-mavx2", "-mfpmath=387"]
BASE = ["-O2", "-fPIC", "-mfma", "-ffp-contract=off", "-w"]
FUN = ["sin","cos","tan","asin","acos","atan","exp","expm1","log","log1p","log2","log10","sinh","cosh","tanh",
       "asinh","acosh","atanh","erf","erfc","tgamma","lgamma","cbrt"]
tmp = "/tmp/oe-build-" + CC + ("-more" if MORE else "")
def build(c):
    d = os.path.join(tmp, "".join(map(str, c))); os.makedirs(d, exist_ok=True)
    if os.path.exists(d + "/done"): return d
    fl = BASE + [f for f, o in zip(FLAGS, c) if o]
    inc = ["-I%s/%s" % (MUSL, p) for p in ("arch/x86_64","arch/generic","obj/src/internal","src/include","src/internal","obj/include","include")]
    src = [s for s in glob.glob(MUSL + "/src/math/*.c") if not s.endswith("l.c") or s.endswith("ceil.c")]
    src = [s for s in src if os.path.basename(s)[:-2] not in ("fma", "fmaf", "ilogb", "ilogbf", "nearbyint", "nearbyintf")]   # not used by the functions below; Clang refuses it with some flags
    if MORE:   # only what the functions below need
        need = FUN + ["pow", "signgam", "sqrt", "fabs", "floor", "scalbn", "lgamma_r", "exp_data", "log_data", "log2_data", "pow_data", "sqrt_data", "rint", "ceil"]
        src = [s for s in src if (n := os.path.basename(s)[:-2]) in need or n.startswith("__") and not n.endswith("f")]
    subprocess.run([CC, "-std=c99", "-nostdinc", "-ffreestanding", "-D_XOPEN_SOURCE=700", "-shared", "-Wl,-Bsymbolic", "-nostdlib"]
                   + inc + fl + src + ["-o", d + "/libmusl.so"], check=True, stderr=subprocess.DEVNULL)
    subprocess.run([CXX, "-shared", "-Wl,-Bsymbolic"] + fl + ["-I" + HERE, "-I" + QD, "-I" + QD + "/include", HERE + "/kernels.cpp"]
                   + [QD + "/src/" + s for s in ("dd_real.cpp", "dd_const.cpp", "bits.cpp", "util.cpp") if os.path.exists(QD + "/src/" + s)]
                   + ["-o", d + "/libk.so"], check=True)
    open(d + "/done", "w").close()
    return d
cs = list(itertools.product((0, 1), repeat=len(FLAGS)))
with ThreadPoolExecutor(4) as p: dirs = dict(zip(cs, p.map(build, cs)))
mp.mp.prec = 300
rng = np.random.default_rng(1)
n = 1000
def dom(f):
    if f in ("asin","acos","atanh"): return rng.uniform(-1, 1, n)
    if f in ("log","log2","log10","lgamma","cbrt"): return 10.0 ** rng.uniform(-5, 5, n)
    if f == "acosh": return 1 + 10.0 ** rng.uniform(-6, 3, n)
    if f == "tgamma": return rng.uniform(0.01, 100, n)
    if f == "erfc": return rng.uniform(-3, 20, n)
    if f == "log1p": return np.where(rng.random(n) < .5, -1, 1) * 10.0 ** rng.uniform(-12, -0.01, n)
    if f in ("sin","cos","tan"): return rng.uniform(-100, 100, n)
    s = np.where(rng.random(n) < .5, -1, 1)
    return s * 10.0 ** rng.uniform(-8, 1.3, n)
REF = {"lgamma": mp.loggamma, "tgamma": mp.gamma, "log2": lambda x: mp.log(x, 2), "cbrt": mp.cbrt}
xs = {f: dom(f) for f in FUN}
ref = {f: [REF.get(f, getattr(mp, f, None))(mp.mpf(float(x))) for x in xs[f]] for f in FUN}
D = ctypes.POINTER(ctypes.c_double)
KER = {"compensated sum": "kahan", "double-double sum": "dd_sum", "double-double dot": "dd_dot", "double-double sqrt": "dd_sqrtsum", "double-double exp": "dd_expsum"}
SETS = 40; m = 1000
A = rng.random((SETS, m)) * 10.0 ** rng.integers(-10, 11, (SETS, m)); B = rng.random((SETS, m))
def kref(k, a, b):
    a = [mp.mpf(float(v)) for v in a]; b = [mp.mpf(float(v)) for v in b]
    if k in ("kahan", "dd_sum"): return mp.fsum(a)
    if k == "dd_dot": return mp.fdot(a, b)
    if k == "dd_sqrtsum": return mp.fsum(mp.sqrt(v) for v in a[:100])
    return mp.fsum(mp.exp(v) for v in b[:100])
kr = {k: [kref(k, a, b) for a, b in zip(A, B)] for k in KER.values()}
res = {}
err = {f: {} for f in FUN + list(KER)}
for c in cs:
    L = ctypes.CDLL(dirs[c] + "/libmusl.so"); K = ctypes.CDLL(dirs[c] + "/libk.so")
    for f in FUN:
        g = getattr(L, f); g.restype = ctypes.c_double; g.argtypes = [ctypes.c_double]
        err[f][c] = np.array([float((mp.mpf(g(float(x))) - r) / r) for x, r in zip(xs[f], ref[f])])
    for name, k in KER.items():
        g = getattr(K, k); g.argtypes = [D, D, ctypes.c_size_t, D]; o = (ctypes.c_double * 2)()
        v = []
        for a, b, r in zip(A, B, kr[k]):
            g(a.ctypes.data_as(D), b.ctypes.data_as(D), m, o); v.append(float((mp.mpf(o[0]) + mp.mpf(o[1]) - r) / r))
        err[name][c] = np.array(v)
if MORE: np.savez_compressed(OUT.replace(".json", "-sizes.npz"), **{f.replace(" ", "_"): np.array([np.minimum(np.abs(err[f][c]), 1).max() for c in cs]) for f in err})   # the largest error of every setting
for f in err:
    # a value with more than 100 % error, or no number at all, has no correct digit and counts as zero, with the error -1
    err[f] = {c: np.where(np.abs(e) <= 1, e, -1.0) for c, e in err[f].items()}
    s = analyse.summary(err[f], (2,) * len(FLAGS), 1.2e-30 if f.startswith("double-double") else 1.1e-14); s["one group"] = group.scan(err[f], (2,) * len(FLAGS)); res[f] = s; analyse.show(f, s)
json.dump({"flags": FLAGS, "cases": {k: {**v, "worst setting": list(v["worst setting"])} for k, v in res.items()}}, open(OUT, "w"), indent=1)
if not MORE: np.savez_compressed(OUT.replace(".json", ".npz"), **{f.replace(" ", "_") + "|" + "".join(map(str, c)): e for f in err for c, e in err[f].items()})
