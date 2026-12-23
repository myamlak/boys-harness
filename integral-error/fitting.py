"""Density fitting with integrals whose Boys function leaves out the exponential above a limit: errors of the two-centre
and three-centre integrals, and changes of the Hartree-Fock and MP2 energies, compared with exact integrals.

usage: fitting.py check
       fitting.py MOLECULE BASIS LIMIT      (fitting sets BASIS-jkfit for Hartree-Fock and BASIS-ri for MP2)
needs pyscf and libenergy.so, see energy.py"""
import sys
import numpy as np
import scipy.linalg
from pyscf import df, scf
from energy import Integrals, ctypes, lib, molecule, pointer


def fitting(o, f, limit, three=True):
    J = np.zeros((f.N, f.N))
    T = np.zeros((f.N, o.N * (o.N + 1) // 2)) if three else None
    lib.Fitting(o.n, pointer(o.table), pointer(o.data), pointer(o.centres), f.n, pointer(f.table), pointer(f.data),
                pointer(f.centres), ctypes.c_double(limit), pointer(J), pointer(T) if three else None)
    return J, T


def factors(J, T):
    """L^-1 T with J = L L^T"""
    return scipy.linalg.solve_triangular(scipy.linalg.cholesky(J, lower=True), T, lower=True, check_finite=False)


def hartree_fock(mol, B, D=None):
    mf = scf.RHF(mol).density_fit()
    mf.with_df._cderi = B
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-11, 1e-10, 100
    mf.kernel(D)
    return mf


def mp2(mf, B):
    mol = mf.mol
    occupied = mol.nelectron // 2
    C, e = mf.mo_coeff, mf.mo_energy
    n = mol.nao
    i, j = np.tril_indices(n)
    ov = np.empty((B.shape[0], occupied, n - occupied))
    for p in range(B.shape[0]):
        full = np.empty((n, n))
        full[i, j] = full[j, i] = B[p]
        ov[p] = C[:, :occupied].T @ full @ C[:, occupied:]
    energy = 0
    for a in range(occupied):
        for b in range(a + 1):
            g = ov[:, a].T @ ov[:, b]
            d = e[a] + e[b] - e[occupied:, None] - e[None, occupied:]
            energy += (1 if a == b else 2) * np.sum(g * (2 * g - g.T) / d)
    return energy


def relative(auxmol, J, delta):
    """largest change relative to the largest integral of the same two shells, for the highest pairs of angular momenta"""
    start = auxmol.ao_loc_nr()
    worst = {}
    for p in range(auxmol.nbas):
        for q in range(p + 1):
            if auxmol.bas_nctr(p) * auxmol.bas_nctr(q) != 1:
                continue
            block = np.s_[start[p]:start[p + 1], start[q]:start[q + 1]]
            if not np.abs(delta[block]).any():
                continue
            r = np.abs(delta[block]).max() / np.abs(J[block]).max()
            key = auxmol.bas_angular(p) + auxmol.bas_angular(q)
            worst[key] = max(worst.get(key, 0), r)
    return worst


def run(name, basis, limit):
    mol = molecule(name, basis)
    o = Integrals(mol)
    print(f"{name} {basis} functions {mol.nao} limit {limit}")
    sets = {k: df.addons.make_auxmol(mol, basis + k) for k in ("-jkfit", "-ri")}
    B = {}
    for k, auxmol in sets.items():
        f = Integrals(auxmol)
        J = auxmol.intor("int2c2e")
        T = df.incore.aux_e2(mol, auxmol, "int3c2e", aosym="s2ij").T
        dJ, dT = fitting(o, f, limit)
        w = np.linalg.eigvalsh(J)
        print(f"{basis + k}: {f.N} functions, highest l {max(auxmol.bas_angular(p) for p in range(auxmol.nbas))}, condition number {w[-1] / w[0]:.1e}")
        print("  largest change: two-centre %.2e  three-centre %.2e" % (np.abs(dJ).max(), np.abs(dT).max()))
        print("  largest relative change of (P|Q) by l_P + l_Q: " + "  ".join(f"{a}: {r:.1e}" for a, r in sorted(relative(auxmol, J, dJ).items())))
        B[k] = {"exact": factors(J, T), "two-centre": factors(J + dJ, T), "both": factors(J + dJ, T + dT)}
    reference = hartree_fock(mol, B["-jkfit"]["exact"])
    correlation = mp2(reference, B["-ri"]["exact"])
    print("HF energy %.8f  MP2 correlation energy %.8f" % (reference.e_tot, correlation))
    D = reference.make_rdm1()
    # every change is measured from a second run with exact integrals, which starts from the same density
    reference = hartree_fock(mol, B["-jkfit"]["exact"], D)
    correlation = mp2(reference, B["-ri"]["exact"])
    for k in ("two-centre", "both"):
        mf = hartree_fock(mol, B["-jkfit"][k], D)
        print("changes with %-10s HF %10.2e  MP2 correlation %10.2e" % (k, mf.e_tot - reference.e_tot, mp2(mf, B["-ri"][k]) - correlation), flush=True)


def check():
    mol = molecule("water", "cc-pvtz")
    auxmol = df.addons.make_auxmol(mol, "cc-pvtz-ri")
    J, T = fitting(Integrals(mol), Integrals(auxmol), -1)
    print("two-centre integrals, largest difference from PySCF   %.1e" % np.abs(J - auxmol.intor("int2c2e")).max())
    print("three-centre integrals, largest difference from PySCF %.1e" % np.abs(T - df.incore.aux_e2(mol, auxmol, "int3c2e", aosym="s2ij").T).max())


if __name__ == "__main__":
    check() if sys.argv[1] == "check" else run(sys.argv[1], sys.argv[2], float(sys.argv[3]))
