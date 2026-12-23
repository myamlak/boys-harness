"""Compares the second derivatives from nuclear.cpp with numerical second derivatives of PySCF integrals.
usage: PRINT_INTEGRALS=1 ./nuclear 3 2 4 77 0 60 | python3 check_nuclear.py 3      (needs pyscf)"""
import sys
import numpy as np
from pyscf import gto

l = int(sys.argv[1])
lines = sys.stdin.read().split("\n")
h = 0.02
step = np.eye(3) * h
first = {-2: 1 / 12, -1: -2 / 3, 1: 2 / 3, 2: -1 / 12}
second = {-2: -1 / 12, -1: 4 / 3, 0: -5 / 2, 1: 4 / 3, 2: -1 / 12}
worst = 0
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

    theirs = []
    for a in range(3):
        for b in range(a, 3):
            if a == b:
                d = sum(w * integrals(C + s * step[a]) for s, w in second.items())
            else:
                d = sum(v * w * integrals(C + s * step[a] + t * step[b]) for s, v in first.items() for t, w in first.items())
            theirs.append(d.ravel() / h ** 2)
    theirs = np.sort(np.abs(np.concatenate(theirs)))
    worst = max(worst, np.abs(ours - theirs).max() / theirs.max())
print(f"l = {l}: largest difference relative to the largest integral {worst:.1e}")
