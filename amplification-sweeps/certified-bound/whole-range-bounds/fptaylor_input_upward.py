"""FPTaylor input for the steps of the upward recurrence from an exact order 0,
with the exponential exact. p1 = F0/2 is exact.  usage: up.py N LO HI (narrow range of x)"""
import sys; import sharp as S
from fractions import Fraction as Q
n=int(sys.argv[1]); lo,hi=map(float,sys.argv[2:4]); r=lambda v:'%d/%d'%Q(v).as_integer_ratio()
f=lambda x: float(S.R.F(0,S.arb(x)).mid()); import math
print("Variables\n float64 x in [%s, %s];\n float64 p1 in [%s, %s];\n float64 h in [%s, %s];\n\nDefinitions"%tuple(map(r,(lo,hi,f(hi)/2,f(lo)/2,math.exp(-hi)/2,math.exp(-lo)/2))))
for l in range(1,n+1):
    if l>1: print(" p%d rnd64= %d/2 * f%d;"%(l,2*l-1,l-1))
    print(" a%d rnd64= p%d - h;\n f%d rnd64= a%d / x;"%(l,l,l,l))
print("\nExpressions\n f = f%d;"%n)
