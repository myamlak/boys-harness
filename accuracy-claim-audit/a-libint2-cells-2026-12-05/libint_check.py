"""Q-698: independent re-check of the Libint2 second-kernel record.
Re-runs the deposited join (paths redirected) and computes whole-band maxima
over (a) all gate args, all orders and (b) comparison set (A1 x>=theta0), all orders."""
import csv,sys
from decimal import Decimal,getcontext
getcontext().prec=60
D=sys.argv[1]
TH=1.0855252345349333; EDGE=5.949924076054242
ref={}
for row in csv.DictReader(open(D+'/reference.csv')):
    x=float(row['x'])
    for n in range(33): ref[(x,n)]=Decimal(row[f'f{n}'])
a={}
for row in csv.DictReader(open(D+'/cells.csv')):
    a[(float(row['x']),int(row['n']))]=(row['recursed'],row['direct'])
lib={}; libref={}
for line in open(D+'/cells.out'):
    if not line.startswith('libint2_chebyshev7 '): continue
    p=dict(q.split('=',1) for q in line.split()[1:])
    k=(float(p['x']),int(p['n'])); lib[k]=(Decimal(p['abs_err']),Decimal(p['rel_err'])); libref[k]=Decimal(p['ref'])
keys=sorted(set(a)&set(ref)&set(lib))
print('cells',len(keys),'args',len({k[0] for k in keys}), 'lib-only',len(set(lib)-set(a)))
def err(k,rel):
    d=abs(Decimal(float(a[k][1]))-ref[k]); return d/ref[k] if rel else d
for band in ('A1','A2'):
  for rel in (False,True):
    for scope in ('whole','cmp'):
      ks=[k for k in keys if (k[0]<EDGE)==(band=='A1') and (scope=='whole' or band=='A2' or k[0]>=TH)]
      ed=max(err(k,rel) for k in ks); el=max(lib[k][1 if rel else 0] for k in ks)
      kd=max(ks,key=lambda k:err(k,rel)); kl=max(ks,key=lambda k:lib[k][1 if rel else 0])
      print(band,'rel' if rel else 'abs',scope,'prod %.4e at'%ed,kd,'lib %.4e at'%el,kl,'ratio %.3f'%(ed/el))
# per-order winners on whole band vs comparison set
for scope in ('cmp','whole'):
  tot=[0,0,0]; prodwins=[]
  for band in ('A1','A2'):
    for rel in (False,True):
      for n in range(33):
        ks=[k for k in keys if k[1]==n and (k[0]<EDGE)==(band=='A1') and (scope=='whole' or band=='A2' or k[0]>=TH)]
        ed=max(err(k,rel) for k in ks); el=max(lib[k][1 if rel else 0] for k in ks)
        if ed<el: tot[0]+=1; prodwins.append((band,'rel' if rel else 'abs',n))
        elif el<ed: tot[1]+=1
        else: tot[2]+=1
  print(scope,'prod',tot[0],'lib',tot[1],'tie',tot[2]); print(prodwins)
# 25-digit gate ref vs 60-digit ref agreement
mx=max(abs(libref[k]-ref[k])/ref[k] for k in keys if ref[k]!=0); print('gate-ref vs 60-digit max rel diff %.3e'%mx)
