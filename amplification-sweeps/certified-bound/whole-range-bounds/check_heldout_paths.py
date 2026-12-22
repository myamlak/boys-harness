"""Largest |r|/C by path on the held-out set.  usage: check_heldout_paths.py CSV"""
import csv,sys,sharp as S
from collections import defaultdict
o={}
R=[r for r in csv.DictReader(open(sys.argv[1],newline='')) if r['method']=='ship' and float(r['x'])>=S.TH0]
for bi,b in((0,'A1'),(1,'A2')):
    Q=[r for r in R if r['band']==b]; xs=sorted({float(r['x']) for r in Q}); ix={x:i for i,x in enumerate(xs)}
    B,_,_=S.bounds(S.Grid(xs,xs),bi)
    for r in Q:
        n=int(r['n']); x=float(r['x']); k='seed' if n==0 else 'up' if x>=S.served(n) else 'fit'
        q=abs(float(r['e'])-float(r['t']))/B[('ship',n)][1][ix[x]]; c=o.setdefault(k,[0,0]); c[0]+=1; c[1]=max(c[1],q)
print(o)
