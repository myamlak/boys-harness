#!/bin/bash
# Energies and field gradients of benzene without the exponential above x = 31 and x = 28.98934. About 15 minutes on four cores.
set -e
PYTHON=${PYTHON:-python3}
mkdir -p out
$PYTHON energy.py check > out/check-energy.txt
$PYTHON fitting.py check > out/check-fitting.txt
for x in 31 28.98934; do
  $PYTHON energy.py benzene cc-pvdz $x > out/energy-benzene-cc-pvdz-$x.txt
  $PYTHON fitting.py benzene cc-pvtz $x > out/fitting-benzene-cc-pvtz-$x.txt
  $PYTHON energy.py benzene cc-pvtz $x first > out/energy-benzene-cc-pvtz-$x.txt
done
