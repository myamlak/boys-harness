"""Q-701: largest {pack,form} coefficient and largest permitted interaction per path, fp64/fp32 (S7.2 sentence)."""
import os, sys, numpy as np
import importlib.util
H=os.environ["BOYS_HARNESS_REPO"]
_s=importlib.util.spec_from_file_location("ep",os.path.join(H,"composition-audit","eta-plus-2026-12-01","eta_plus_counts.py"))
ep=importlib.util.module_from_spec(_s); _s.loader.exec_module(ep)
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'q701_design_check.py')).read().split('# pathwise:')[0])
configs, comps, Phi = basis([3,2,3,2])
supp=[frozenset(i for i,r in enumerate(al) if r) for al in comps]
P,J,F,E=0,1,2,3
K1,K2=frozenset({P,F,E}),frozenset({P,J})
perm=[any(s<=C for C in (K1,K2)) for s in supp]
for arm in ["fused","separate"]:
    d=ep.m84.fc.load_route(os.path.join(H,"composition-audit/records/cells",f"cells-msvc-{arm}.csv.xz"),arm)
    R=d["R"]
    for lane in ["fp64","fp32"]:
        li=ep.m84.fc.LANES.index(lane)
        out={}
        for base,name in [(0,'cheb-sc'),(36,'cheb-h'),(72,'rat-sc'),(108,'rat-h')]:
            Y=R[li,:,base:base+36].astype(float)       # points x 36
            C=Y@Phi/36.0
            pf=[k for k in range(36) if supp[k]==frozenset({J,F})]
            permint=[k for k in range(36) if perm[k] and len(supp[k])>=2]
            out[name]=(np.abs(C[:,pf]).max(), np.abs(C[:,permint]).max())
        print(arm,lane,{k:('%.3g'%a,'%.3g'%b) for k,(a,b) in out.items()})
