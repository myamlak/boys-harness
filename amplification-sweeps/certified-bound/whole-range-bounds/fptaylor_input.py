"""FPTaylor input for the direct evaluator. usage: D=DEGREE python3 fptaylor_input.py BAND(0|1) ORDER LO HI > in.txt"""
import sys; import sharp as S
bi,n=int(sys.argv[1]),int(sys.argv[2]); a,b,c=S.fit(n,bi); 
import os; c=c[:int(os.environ.get("D","99"))+1]; d=len(c)-1
lo,hi=((S.TH0,S.B1),(S.B1,S.X0))[bi]
if len(sys.argv)>3: lo,hi=map(float,sys.argv[3:5])
f=lambda v: ('(%s)'%(lambda q: '%d/%d'%q)(v.as_integer_ratio())) if True else 0
print("Variables\n float64 x in [%s, %s];\n\nDefinitions"%tuple(('%d/%d'%v.as_integer_ratio()) for v in (lo,hi)))
print(" den = %s;"%f(b-a)); 
from fractions import Fraction as Q; assert Q(b)-Q(a)==Q(b-a)
assert a==0 or hi<=2*a  # x - a is exact
print(" y = 2 * (x - %s);\n q rnd64= y / den;"%f(a) if a else " y = 2 * x;\n q rnd64= y / den;"); print(" t rnd64= q - 1;"); 
T=lambda k: 't' if k==1 else 'T%d'%k
for k in range(2,d+1):
    p='1' if k==2 else T(k-2)
    print(" m%d rnd64= (2*t) * %s;\n T%d rnd64= m%d - %s;"%(k,T(k-1),k,k,p))
for k in range(d,-1,-1):
    print((" p%d rnd64= %s * %s;"%(k,f(c[k]),T(k))) if k else " p0 = %s;"%f(c[0]))
v=['p%d'%k for k in range(d,-1,-1)]; i=0
while len(v)>1:
    w=[]
    for j in range(0,len(v)-1,2): print(" s%d rnd64= %s + %s;"%(i,v[j],v[j+1])); w.append('s%d'%i); i+=1
    v=w+([v[-1]] if len(v)%2 else [])
print("\nExpressions\n f = %s;"%v[0])
