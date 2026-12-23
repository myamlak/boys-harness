"""Hartree-Fock and MP2 energies and electric field gradients with integrals whose Boys function leaves out the
exponential above a limit, compared with the same calculation with exact integrals.

usage: energy.py check                    integrals of energy.cpp against PySCF
       energy.py MOLECULE BASIS LIMIT     full calculation (up to about 130 functions)
       energy.py MOLECULE BASIS LIMIT first      Hartree-Fock energy to first order, no storage of integrals
needs pyscf and libenergy.so (g++ -std=c++20 -O3 -mavx2 -mfma -fopenmp -shared -fPIC energy.cpp -o libenergy.so)"""
import ctypes
import math
import sys
import time
import numpy as np
from pyscf import gto, mp, scf

lib = ctypes.CDLL("./libenergy.so")
BOHR = 0.529177210903


def ring(radius, symbol):
    return "".join(f"{symbol} {radius * math.cos(i * math.pi / 3)} {radius * math.sin(i * math.pi / 3)} 0; " for i in range(6))


GEOMETRY = {
    "water": "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
    "nitrogen": "N 0 0 0; N 0 0 1.0977",
    "hydrogen-fluoride": "F 0 0 0; H 0 0 0.9168",
    "benzene": ring(1.391, "C") + ring(2.471, "H"),
}


def pointer(a):
    return a.ctypes.data_as(ctypes.c_void_p)


class Integrals:
    """hands the shells of a PySCF molecule to energy.cpp, one shell for every contraction"""

    def __init__(self, mol):
        table, data, centres = [], [], []
        for i in range(mol.nbas):
            exponents = mol.bas_exp(i)
            for c in mol._libcint_ctr_coeff(i).T:
                table.append([mol.bas_angular(i), len(exponents), len(data), len(data) + len(exponents)])
                data += list(exponents) + list(c)
                centres.append(mol.bas_coord(i))
        self.table, self.data = np.array(table, np.int32), np.array(data, float)
        self.centres, self.n, self.N = np.array(centres, float), len(table), mol.nao

    def two(self, limit, store=True, density=None):
        pairs = self.N * (self.N + 1) // 2
        out = np.zeros(pairs * (pairs + 1) // 2) if store else None
        energy, largest = ctypes.c_double(), ctypes.c_double()
        lib.TwoElectron(self.n, pointer(self.table), pointer(self.data), pointer(self.centres), ctypes.c_double(limit),
                        pointer(out) if store else None, None if density is None else pointer(density),
                        ctypes.byref(energy), ctypes.byref(largest))
        return out, energy.value, largest.value

    def one(self, limit, derivatives, point):
        out = np.zeros((6 if derivatives else 1, self.N, self.N))
        point = np.array(point, float)
        lib.OneElectron(self.n, pointer(self.table), pointer(self.data), pointer(self.centres), ctypes.c_double(limit),
                        derivatives, pointer(point), pointer(out))
        return out


def molecule(name, basis):
    return gto.M(atom=GEOMETRY[name], basis=basis, verbose=0)


def check():
    mol = molecule("hydrogen-fluoride", "cc-pvqz")
    ours = Integrals(mol)
    eri = ours.two(-1)[0]
    print("two-electron integrals, largest difference from PySCF %.1e" % np.abs(eri - mol.intor("int2e", aosym="s8")).max())
    v = -sum(mol.atom_charge(a) * ours.one(-1, 0, mol.atom_coord(a))[0] for a in range(mol.natm))
    print("nuclear attraction integrals, largest difference   %.1e" % np.abs(v - mol.intor("int1e_nuc")).max())
    with mol.with_rinv_origin(mol.atom_coord(0)):
        p, q = (mol.intor(k).reshape(3, 3, mol.nao, mol.nao) for k in ("int1e_ipiprinv", "int1e_iprinvip"))
    full = p + p.transpose(1, 0, 3, 2) + q + q.transpose(1, 0, 2, 3)
    trace = np.einsum("aaij->ij", full) / 3
    ref = np.array([full[2, 2] - trace, full[1, 2], full[1, 1] - trace, full[0, 2], full[0, 1], full[0, 0] - trace])
    print("field gradient integrals, largest difference       %.1e" % np.abs(ours.one(-1, 2, mol.atom_coord(0)) - ref).max())


def run(name, basis, limit, first):
    start = time.time()
    mol = molecule(name, basis)
    ours = Integrals(mol)
    mf = scf.RHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-9
    mf.max_cycle = 100
    mf.kernel()
    D = mf.make_rdm1()
    V = -sum(mol.atom_charge(a) * ours.one(limit, 0, mol.atom_coord(a))[0] for a in range(mol.natm))
    print(f"{name} {basis} functions {mol.nao} limit {limit}")
    print(f"HF energy {mf.e_tot:.10f}")
    print("largest change of a nuclear attraction integral %.2e" % np.abs(V).max())
    if first:
        _, change, largest = ours.two(limit, False, np.ascontiguousarray(D))
        print("largest change of a two-electron integral       %.2e" % largest)
        print("first order change of the HF energy: two-electron %.2e  nuclear attraction %.2e" % (change, np.sum(V * D)))
    else:
        delta, _, largest = ours.two(limit)
        print("largest change of a two-electron integral       %.2e" % largest)
        eri, h = mol.intor("int2e", aosym="s8"), mf.get_hcore()
        first_order = Integrals.two(ours, limit, False, np.ascontiguousarray(D))[1]
        results = []
        for label, e, k in (("exact", eri, h), ("two-electron", eri + delta, h), ("both", eri + delta, h + V)):
            m = scf.RHF(mol)
            m._eri, m.get_hcore = e, lambda *args, k=k: k
            m.conv_tol, m.conv_tol_grad, m.max_cycle = 1e-13, 1e-9, 100
            m.kernel(D)
            m2 = mp.MP2(m).run()
            results.append((label, m.e_tot, m2.e_corr, m.make_rdm1()))
        for label, e, c, _ in results[1:]:
            print("change of the HF energy %10.2e  of the MP2 correlation energy %10.2e  (%s)" % (e - results[0][1], c - results[0][2], label))
        print("first order change of the HF energy: two-electron %.2e  nuclear attraction %.2e" % (first_order, np.sum(V * D)))
    for a in range(mol.natm):
        if a and mol.atom_symbol(a) == mol.atom_symbol(a - 1):
            continue
        g, d = (np.einsum("cij,ij->c", ours.one(x, 2, mol.atom_coord(a)), D) for x in (-1, limit))
        print("electronic field gradient at %s, largest component %.6f, largest change %.2e" % (mol.atom_symbol(a), np.abs(g).max(), np.abs(d).max()))
    print("seconds %.0f" % (time.time() - start), file=sys.stderr)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    else:
        run(sys.argv[1], sys.argv[2], float(sys.argv[3]), len(sys.argv) > 4)
