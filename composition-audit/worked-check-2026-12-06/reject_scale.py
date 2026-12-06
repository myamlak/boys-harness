import os, numpy as np, lzma, csv, importlib.util
H=os.environ["BOYS_HARNESS_REPO"]
spec=importlib.util.spec_from_file_location("ep",os.path.join(H,"composition-audit","eta-plus-2026-12-01","eta_plus_counts.py"))
ep=importlib.util.module_from_spec(spec); spec.loader.exec_module(ep)
m84=ep.m84; LD=np.longdouble
path=os.path.join(H,"composition-audit/records/cells/cells-msvc-fused.csv.xz")
d=m84.fc.load_route(path,"fused"); R=d["R"]; xs=list(d['xs']); ns=list(d['ns'])
ratio={}
with lzma.open(path,'rt') as f:
    for r in csv.DictReader(f):
        if r['precision']=='fp64' and r['route']=='chebyshev' and r['scheme']=='split-clenshaw' and r['partition']=='shipped' and r['pack']=='arguments' and r['form']=='exact-division' and r['exp']=='accurate':
            ratio[(int(r['n']),float(r['x']))]=float(r['fn'])/float(r['f0']) if float(r['f0'])!=0 else 1.0
phi,g=ep.basis_and_g([2,2,3,2,3,2]); q=m84.Q_IDX; p=m84.P_IDX; t=m84.T_IDX; n=m84.N
cells=m84.CELLS; nd=m84.ND; inv=m84.invPP.astype(LD); pos=m84.pos
tl=np.array([pos[int(x)] for x in t]); pp=phi[np.ix_(cells,p)]; mean_abs=np.abs(phi[cells,:]).mean(axis=0)
eps=LD(2e-29); delta=np.array([eps*(np.abs(inv[pos[int(x)],:])*mean_abs[p]).sum() for x in t])
kappa=m84.kappa_t.astype(LD); lane=m84.fc.LANES.index("fp64")
u64=64*2.0**-53; a=b=c=tot=0
for point in range(R.shape[1]):
    vec=R[lane,point,:].astype(LD); cc=phi.T@vec/n; eta=(g[q]*np.abs(cc[q])).sum()
    est=np.abs((inv@(pp.T@vec[cells]/nd))[tl]); rej=est>kappa*eta+delta
    if rej.any():
        tot+=1; mx=float(est[rej].max())
        nn=ns[point//26] if len(ns)==33 else None; xx=xs[point%26]
        a+= mx<=u64; b+= mx<=u64*ratio[(nn,xx)]; c+= mx>1e-15
print("rejecting",tot,"<=64u",a,"<=64u Fn/F0",b,">1e-15",c)
