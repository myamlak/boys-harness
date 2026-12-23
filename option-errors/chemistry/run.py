"""B3LYP energies of small molecules for every combination of four approximations (PySCF)."""
import itertools, json, os, sys, time
import numpy as np
from pyscf import gto, dft
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import analyse, group
MOL = {
 "water": "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
 "ammonia": "N 0 0 0.1127; H 0 0.9377 -0.2630; H 0.8121 -0.4689 -0.2630; H -0.8121 -0.4689 -0.2630",
 "formaldehyde": "O 0 0 0.6745; C 0 0 -0.5290; H 0 0.9376 -1.1212; H 0 -0.9376 -1.1212",
 "nitrogen": "N 0 0 0; N 0 0 1.0977",
 "hydrogen sulfide": "S 0 0 0.1030; H 0 0.9616 -0.8240; H 0 -0.9616 -0.8240",
 "chlorine fluoride": "Cl 0 0 0; F 0 0 1.6283",
 "water dimer": "O -1.551 -0.115 0; H -1.934 0.763 0; H -0.600 0.041 0; O 1.351 0.111 0; H 1.680 -0.374 -0.759; H 1.680 -0.374 0.759",
}
OPT = ["density fitting", "small auxiliary basis", "coarse grid", "pruned grid", "loose integral threshold", "loose convergence"]
def energy(name, a):
    m = gto.M(atom=MOL[name], basis="def2-svp", verbose=0)
    f = dft.RKS(m); f.xc = "b3lyp"
    if a[0]: f = f.density_fit(auxbasis="def2-svp-jkfit" if a[1] else "def2-qzvp-jkfit")
    f.grids.level = 1 if a[2] else 5; f.grids.prune = dft.gen_grid.nwchem_prune if a[3] else None
    f.direct_scf = True; f.max_memory = 4000
    f._eri = None
    f._is_mem_enough = lambda: False      # integrals are recomputed, so that the threshold is used
    f.direct_scf_tol = 1e-6 if a[4] else 1e-14
    f.conv_tol = 1e-4 if a[5] else 1e-11; f.conv_tol_grad = 1e-2 if a[5] else 1e-6
    f.small_rho_cutoff = 0
    return f.kernel()
if __name__ == "__main__":
    out = sys.argv[1]; res = {}
    for name in (sys.argv[2:] or MOL):
        t = time.time()
        E = {a: energy(name, a) for a in itertools.product((0, 1), repeat=6)}
        z = (0,) * 6
        err = {a: np.array([e - E[z]]) for a, e in E.items()}
        s = analyse.summary(err, (2,) * 6)
        add = {a: sum(err[tuple(int(i == j) for j in range(6))][0] for i in range(6) if a[i]) for a in E}
        s["largest departure from the signed sum"] = max(abs(err[a][0] - add[a]) for a in E)
        s["energies"] = {"".join(map(str, a)): e for a, e in E.items()}
        res[name] = s; analyse.show(name, s); print("   departure %.1e  alone %s  %.0f s" % (s["largest departure from the signed sum"], ["%.1e" % v for v in s["alone"]["figures"].values()], time.time() - t), flush=True)
    json.dump({"options": OPT, "cases": res}, open(out, "w"), indent=1)
