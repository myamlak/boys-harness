"""Largest eta_plus - eta (full-cube measurement and transform allowance) per build and lane: D84 pooled cube and D21 pathwise cubes."""
import os, numpy as np, importlib.util
H=os.environ["BOYS_HARNESS_REPO"]
s=importlib.util.spec_from_file_location("ep",os.path.join(H,"composition-audit","eta-plus-2026-12-01","eta_plus_counts.py"))
ep=importlib.util.module_from_spec(s); s.loader.exec_module(ep)
m84=ep.m84; LD=np.longdouble
phi,g=ep.basis_and_g([2,2,3,2,3,2]); q=m84.Q_IDX; n=m84.N
factor=(g[q]*np.abs(phi).mean(axis=0)[q]).sum(); gamma=2*(n+1)*ep.U80/(1-2*(n+1)*ep.U80)
phi_abs_t=np.abs(phi).T
for arm in ["fused","separate"]:
    d=m84.fc.load_route(os.path.join(H,"composition-audit/records/cells",f"cells-msvc-{arm}.csv.xz"),arm); R=d["R"]
    for lane,eps in (("fp64",LD(2e-29)),("fp32",LD(1e-22))):
        li=m84.fc.LANES.index(lane); mx=0; mxrel=0
        for pt in range(R.shape[1]):
            vec=R[li,pt,:].astype(LD); c=phi.T@vec/n; eta=(g[q]*np.abs(c[q])).sum()
            add=factor*eps+gamma*ep.transform_bound(phi_abs_t,g,q,np.abs(vec),n)
            mx=max(mx,float(add))
        print(arm,lane,"max(eta_plus-eta) = %.3g"%mx)

# D21 pathwise check: each fixed (route, scheme) path, options (partition, pack, form, exp).
phi4, g4 = ep.basis_and_g([3, 2, 3, 2])
n4 = phi4.shape[0]
# support of each component from the per-option row indices (index order 12p+6j+2f+e)
import itertools
rows = list(itertools.product(range(3), range(2), range(3), range(2)))
K1, K2 = {0, 2, 3}, {0, 1}
supp = [frozenset(i for i, r in enumerate(rw) if r != 0) for rw in rows]
q4 = np.array([k for k, s in enumerate(supp) if not (s <= K1 or s <= K2)])
assert len(q4) == 15
factor4 = (g4[q4] * np.abs(phi4).mean(axis=0)[q4]).sum()
gamma4 = 2 * (n4 + 1) * ep.U80 / (1 - 2 * (n4 + 1) * ep.U80)
phi4_abs_t = np.abs(phi4).T
for arm in ["fused", "separate"]:
    d = m84.fc.load_route(os.path.join(H, "composition-audit/records/cells", f"cells-msvc-{arm}.csv.xz"), arm); R = d["R"]
    for lane, eps in (("fp64", LD(2e-29)), ("fp32", LD(1e-22))):
        li = m84.fc.LANES.index(lane); mx = 0
        for pt in range(R.shape[1]):
            full = R[li, pt, :].astype(LD)
            for path in range(4):
                vec = full[36 * path:36 * path + 36]
                add = factor4 * eps + gamma4 * ep.transform_bound(phi4_abs_t, g4, q4, np.abs(vec), n4)
                mx = max(mx, float(add))
        print(arm, lane, "D21 pathwise max(eta_plus-eta) = %.3g" % mx, "factor %.6f" % float(factor4))
