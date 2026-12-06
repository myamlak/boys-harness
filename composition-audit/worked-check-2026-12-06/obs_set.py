import os, numpy as np, importlib.util
H=os.environ["BOYS_HARNESS_REPO"]
spec=importlib.util.spec_from_file_location("ep",os.path.join(H,"composition-audit","eta-plus-2026-12-01","eta_plus_counts.py"))
ep=importlib.util.module_from_spec(spec); spec.loader.exec_module(ep)
m84=ep.m84; LD=np.longdouble
for arm in ["fused","separate"]:
    data=m84.fc.load_route(os.path.join(H,"composition-audit","records","cells",f"cells-msvc-{arm}.csv.xz"),arm)
    R=data["R"]; print(arm, [k for k in data.keys()])
    phi,g=ep.basis_and_g([2,2,3,2,3,2]); q=m84.Q_IDX; p=m84.P_IDX; t=m84.T_IDX; n=m84.N
    cells=m84.CELLS; nd=m84.ND; inv=m84.invPP.astype(LD); pos=m84.pos
    tl=np.array([pos[int(x)] for x in t]); pp=phi[np.ix_(cells,p)]; mean_abs=np.abs(phi[cells,:]).mean(axis=0)
    eps=LD(2e-29); delta=np.array([eps*(np.abs(inv[pos[int(x)],:])*mean_abs[p]).sum() for x in t])
    kappa=m84.kappa_t.astype(LD); lane=m84.fc.LANES.index("fp64"); non=[]
    for point in range(R.shape[1]):
        vec=R[lane,point,:].astype(LD); c=phi.T@vec/n; eta=(g[q]*np.abs(c[q])).sum()
        chat=inv@(pp.T@vec[cells]/nd); est=np.abs(chat[tl])
        if not (est>kappa*eta+delta).any(): non.append(point)
    pts=data.get("points") or data.get("POINTS")
    print(arm,"non-rejecting",len(non), [pts[i] for i in non] if pts is not None else non[:80])
