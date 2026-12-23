"""Compares the derivatives from nuclear.cpp with PySCF: the second derivatives (electric field gradient) with numerical
derivatives of the attraction integrals, and the fourth derivatives (second derivatives of the electric field gradient)
with numerical second derivatives of analytic field gradient integrals.
usage: PRINT_INTEGRALS=1 ./nuclear 3 2 4 77 0 60 | python3 check_nuclear.py 3 2
       PRINT_INTEGRALS=1 ./nuclear 3 4 4 77 0 60 | python3 check_nuclear.py 3 4      (needs pyscf)"""
import sys
import numpy as np
from pyscf import gto

l, derivatives = int(sys.argv[1]), int(sys.argv[2])
lines = sys.stdin.read().split("\n")
h = 0.02
step = np.eye(3) * h
first = {-2: 1 / 12, -1: -2 / 3, 1: 2 / 3, 2: -1 / 12}
second = {-2: -1 / 12, -1: 4 / 3, 0: -5 / 2, 1: 4 / 3, 2: -1 / 12}
worst = 0
compared = 0
for i, line in enumerate(lines):
    if not line.startswith("shells"):
        continue
    q = list(map(float, line.split()[1:]))
    A, B, C = np.array(q[2::3]), np.array(q[3::3]), np.array(q[4::3])
    ours = np.sort(np.abs(np.array(lines[i + 1].split()[1:], float)))
    mol = gto.M(atom=[["H1", A], ["H2", B]], unit="B", basis={"H1": [[l, [q[0], 1]]], "H2": [[l, [q[1], 1]]]}, spin=0)

    def integrals(origin):
        with mol.with_rinv_origin(origin):
            return mol.intor("int1e_rinv")[:2 * l + 1, 2 * l + 1:]

    def field_gradient(origin):
        n = mol.nao
        with mol.with_rinv_origin(origin):
            p, q = (mol.intor(k).reshape(3, 3, n, n) for k in ("int1e_ipiprinv", "int1e_iprinvip"))
        full = p + p.transpose(1, 0, 3, 2) + q + q.transpose(1, 0, 2, 3)
        full -= np.einsum("aaij,bc->bcij", full, np.eye(3)) / 3
        return np.array([full[a, b] for a in range(3) for b in range(a, 3)])[:, :2 * l + 1, 2 * l + 1:]

    values = integrals if derivatives == 2 else field_gradient
    theirs = []
    for a in range(3):
        for b in range(a, 3):
            if a == b:
                d = sum(w * values(C + s * step[a]) for s, w in second.items())
            else:
                d = sum(v * w * values(C + s * step[a] + t * step[b]) for s, v in first.items() for t, w in first.items())
            theirs.append(d.ravel() / h ** 2)
    if derivatives == 2:
        third = (theirs[0] + theirs[3] + theirs[5]) / 3
        for k in (0, 3, 5):
            theirs[k] = theirs[k] - third
    theirs = np.sort(np.abs(np.concatenate(theirs)))
    compared += 1
    worst = max(worst, np.abs(ours - theirs).max() / theirs.max())
if not compared:
    sys.exit("no integrals on the input, see the usage above")
print(f"l = {l}, {derivatives} derivatives: largest difference relative to the largest integral {worst:.1e}")
