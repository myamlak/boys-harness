"""Compare the C library's exp(-x), as Python's math.exp gives it on the
machine that runs this script, with the system exponential recorded for the
1,300 held-out arguments (held-out-validation/heldout-exp/exp_bits.txt).

Usage: python -I exp_compare.py <path to exp_bits.txt>
Prints the number of arguments and, for each argument where the two differ,
x and the difference in units in the last place."""
import math
import struct
import sys

n = 0
diff = []
for line in open(sys.argv[1]):
    xbits, ebits = line.split()[:2]
    x = struct.unpack("<d", struct.pack("<Q", int(xbits, 16)))[0]
    mine = struct.unpack("<Q", struct.pack("<d", math.exp(-x)))[0]
    n += 1
    if mine != int(ebits, 16):
        diff.append((x, mine - int(ebits, 16)))
print("arguments", n, "differing", len(diff))
for x, d in diff:
    print(repr(x), "ulp", d)
