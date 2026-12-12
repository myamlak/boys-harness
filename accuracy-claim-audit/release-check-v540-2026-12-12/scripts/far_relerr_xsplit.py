"""Split the default far arm's >1% relative-error cells by argument (reads far_relerr_cells.tsv)."""
import sys
c_lo = c_hi = 0; zero = 0
for line in open(sys.argv[1]):
    n, x, rel, ret = line.split()
    x = float(x); rel = float(rel)
    if rel > 0.01:
        if x <= 50: c_lo += 1
        else: c_hi += 1
        if float(ret) == 0.0: zero += 1
print("cells rel>1%: x<=50:", c_lo, " x>50:", c_hi, " of which zero returns:", zero)
