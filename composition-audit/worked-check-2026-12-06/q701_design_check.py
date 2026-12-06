"""Independent recomputation of the D21 and D84 design constants printed in Paper D r4.
Pure numpy, written for Q-701; does not import any deposited module."""
import itertools, numpy as np
R2, R3 = np.sqrt(2.0), np.sqrt(3.0)
ROWS = {2: np.array([[1, 1], [1, -1]], float),
        3: np.array([[1, 1, 1], [np.sqrt(1.5), 0, -np.sqrt(1.5)], [-1/R2, 2/R2, -1/R2]], float)}

def basis(levels):
    configs = list(itertools.product(*[range(L) for L in levels]))   # lexicographic = mixed-radix index
    comps = list(itertools.product(*[range(L) for L in levels]))
    Phi = np.array([[np.prod([ROWS[levels[i]][al[i], a[i]] for i in range(len(levels))]) for al in comps] for a in configs])
    return configs, comps, Phi

def analyse(name, levels, names, cones, design):
    configs, comps, Phi = basis(levels)
    N = len(configs)
    supp = [frozenset(i for i, r in enumerate(al) if r) for al in comps]
    perm = [any(s <= C for C in cones) for s in supp]
    I = [k for k in range(N) if perm[k]]; Q = [k for k in range(N) if not perm[k]]
    T = [k for k in I if len(supp[k]) >= 2]
    G = np.abs(Phi).max(axis=0)
    D = np.array(design); r = len(D)
    PI, PQ = Phi[np.ix_(D, I)], Phi[np.ix_(D, Q)]
    Om = PI.T @ PI / r; rank = np.linalg.matrix_rank(Om)
    Oinv = np.linalg.inv(Om); A = Oinv @ (PI.T @ PQ / r)
    pos = {k: j for j, k in enumerate(I)}
    Ti = [pos[k] for k in T]
    kap = (np.abs(A[Ti, :]) / G[Q]).max(axis=1)
    resid = Phi[:, Q] - Phi[:, T] @ A[Ti, :]
    kj_beta = np.abs(resid).max(axis=0) / G[Q]
    amp = (np.abs(Oinv) @ G[I]).max()
    phibar = np.abs(PI).mean(axis=0)
    Aal = np.abs(Oinv) @ phibar
    print(f"== {name}: N={N} |I|={len(I)} |T|={len(T)} |Q|={len(Q)} runs={r} rank={rank}")
    print(f"   kappa_max={kap.max():.6f} sum_T G*kappa={np.sum(G[T]*kap):.6f} kappa_joint={kj_beta.max():.6f}"
          f" distinct beta ratios={sorted(set(np.round(kj_beta,6)))}")
    print(f"   amplification={amp:.6f} max_T A_alpha={Aal[Ti].max():.6f} sum_T G*A={np.sum(G[T]*Aal[Ti]):.6f}")
    print(f"   basis factor sum_Q G*mean|Phi| (full cube)={np.sum(G[Q]*np.abs(Phi[:,Q]).mean(axis=0)):.6f}")
    return dict(I=I, Q=Q, T=T, A=A, supp=supp, Phi=Phi)

# pathwise: partition(3) pack(2) form(3) exp(2); index 12p+6j+2f+e
P, J, F, E = 0, 1, 2, 3
d21 = [0,1,2,4,7,9,11,12,13,14,16,19,21,23,24,25,26,28,31,33,35]
idx = lambda p,j,f,e: 12*p+6*j+2*f+e
chk = sorted({idx(p,0,f,0) for p in range(3) for f in range(3)} | {idx(p,1,f,1) for p in range(3) for f in range(3)} | {idx(p,0,0,1) for p in range(3)})
print("D21 list matches construction:", chk == d21)
analyse("D21 pathwise", [3,2,3,2], "part pack form exp", [frozenset({P,F,E}), frozenset({P,J})], d21)
analyse("full pathwise (36)", [3,2,3,2], "", [frozenset({P,F,E}), frozenset({P,J})], list(range(36)))
# pooled: route(2) scheme(2) partition(3) pack(2) form(3) exp(2); 72u+36v+12m+6j+2f+g
U,V,M,Jp,Fp,Gp = range(6)
d84 = [k for k in range(144) if (k//6)%2==0] + [72*u+36*v+12*m+6 for u in range(2) for v in range(2) for m in range(3)]
print("D84 added:", sorted(d84)[-0:] and [k for k in d84 if (k//6)%2==1])
res = analyse("D84 pooled", [2,2,3,2,3,2], "", [frozenset({U,V,M,Fp,Gp}), frozenset({U,V,M,Jp})], d84)
# zeta on {pack, form}: aliases onto T
z = [k for k in res['Q'] if res['supp'][k] == frozenset({Jp,Fp})]
pos = {k: j for j, k in enumerate(res['I'])}
print("  {pack,form} comps:", len(z), " max |alias onto T| =", max(abs(res['A'][pos[t], res['Q'].index(k)]) for k in z for t in res['T']))
r21 = analyse("D21 again for zeta", [3,2,3,2], "", [frozenset({P,F,E}), frozenset({P,J})], d21)
z = [k for k in r21['Q'] if r21['supp'][k] == frozenset({J,F})]
pos = {k: j for j, k in enumerate(r21['I'])}
print("  D21 {pack,form} max |alias onto T| =", max(abs(r21['A'][pos[t], r21['Q'].index(k)]) for k in z for t in r21['T']))
