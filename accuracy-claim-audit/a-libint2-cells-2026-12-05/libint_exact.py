"""Q-698: recompute Libint2 Chebyshev7 errors exactly (double value from %.17g, 60-digit ref)
instead of the probe's long-double error against the 25-digit gate reference; redo winners."""
import csv,sys
from decimal import Decimal,getcontext
getcontext().prec=80
D=sys.argv[1]; TH=1.0855252345349333; E=5.949924076054242
ref={}
for row in csv.DictReader(open(D+'/reference.csv')):
    x=float(row['x'])
    for n in range(33): ref[(x,n)]=Decimal(row[f'f{n}'])
a={(float(r['x']),int(r['n'])):float(r['direct']) for r in csv.DictReader(open(D+'/cells.csv'))}
lib={};libp={}
for line in open(D+'/cells.out'):
    if not line.startswith('libint2_chebyshev7 '): continue
    p=dict(q.split('=',1) for q in line.split()[1:]); k=(float(p['x']),int(p['n']))
    lib[k]=float(p['value']); libp[k]=(Decimal(p['abs_err']),Decimal(p['rel_err']))
keys=sorted(set(a)&set(ref)&set(lib))
def e(v,k,rel):
    d=abs(Decimal(v)-ref[k]); return d/ref[k] if rel else d
# The probe's extended-precision error underflows to zero on cells whose exact
# error is tiny but nonzero; those cells cannot enter a relative difference
# (it would read 1.0 by construction). The maximum is taken over the cells
# where both errors are nonzero, and the excluded cells are counted.
both=[k for k in keys if e(lib[k],k,False)>0 and libp[k][0]>0]
mx=max(abs(e(lib[k],k,False)-libp[k][0])/e(lib[k],k,False) for k in both)
zprobe=sum(1 for k in keys if e(lib[k],k,False)>0 and libp[k][0]==0)
zexact=sum(1 for k in keys if e(lib[k],k,False)==0)
mad=max(abs(e(lib[k],k,False)-libp[k][0]) for k in both)
print('max rel diff probe abs_err vs exact: %.3e (over %d cells with both errors nonzero; %d probe-zero and %d exact-zero cells excluded; max absolute diff %.3e)'%(mx,len(both),zprobe,zexact,mad))
tot=[0,0,0];wins=[];margins=[]
for band in ('A1','A2'):
  for rel in (False,True):
    for n in range(33):
      ks=[k for k in keys if k[1]==n and (k[0]<E)==(band=='A1') and (band=='A2' or k[0]>=TH)]
      ed=max(e(a[k],k,rel) for k in ks); el=max(e(lib[k],k,rel) for k in ks)
      elp=max(libp[k][1 if rel else 0] for k in ks)
      margins.append((abs(ed-el)/max(ed,el),band,rel,n))
      if (ed<el)!=(ed<elp): print('winner flips with exact ref',band,rel,n)
      if ed<el: tot[0]+=1; wins.append((band,'rel' if rel else 'abs',n))
      elif el<ed: tot[1]+=1
      else: tot[2]+=1
print('exact: prod',tot[0],'lib',tot[1],'tie',tot[2])
margins.sort(); print('smallest relative gaps between maxima:',[(f'{float(m):.2e}',b,'rel' if r else 'abs',n) for m,b,r,n in margins[:5]])
for band in ('A1','A2'):
  for rel in (False,True):
    ks=[k for k in keys if (k[0]<E)==(band=='A1') and (band=='A2' or k[0]>=TH)]
    ed=max(e(a[k],k,rel) for k in ks); el=max(e(lib[k],k,rel) for k in ks); print(band,rel,'%.4e %.4e %.3f'%(ed,el,ed/el))
