import csv, math
from decimal import Decimal, getcontext
getcontext().prec = 60
HARNESS = r'C:/Users/myaml/dev/papers-harness-repo'
CELLS = HARNESS + '/amplification-sweeps/amplification-form/results/cells.csv'
REF = HARNESS + '/amplification-sweeps/amplification-form/data/reference.csv'
LIB = r'C:/Users/myaml/dev/_a-libint2/cells.out'
THETA0 = 1.0855252345349333

# reference: (x,n) -> Decimal
ref = {}
with open(REF, newline='') as fh:
    for row in csv.DictReader(fh):
        x = float(row['x']); band = row['band']
        for n in range(33):
            ref[(x, n)] = Decimal(row[f'f{n}'])

# A delivered values
a = {}
with open(CELLS, newline='') as fh:
    for row in csv.DictReader(fh):
        a[(float(row['x']), int(row['n']))] = (float(row['recursed']), float(row['direct']))

# libint2 chebyshev7 per-cell
lib = {}
with open(LIB) as fh:
    for line in fh:
        if not line.startswith('libint2_chebyshev7 '):
            continue
        parts = dict(p.split('=', 1) for p in line.split()[1:])
        lib[(float(parts['x']), int(parts['n']))] = (float(parts['abs_err']), float(parts['rel_err']))

keys = sorted(set(a) & set(ref) & set(lib))
print('joined cells', len(keys), 'unique x', len({k[0] for k in keys}))

def errs(val, r, rel):
    d = Decimal(val) - r
    if rel:
        return abs(d / r) if r != 0 else Decimal(0)
    return abs(d)

# per band/metric/order winners over the comparison set
results = []
bands = {'A1': [], 'A2': []}
for (x, n) in keys:
    bands['A1' if x < 5.949924076054242 else 'A2'].append((x, n))
for band, xs in bands.items():
    for rel, mname in ((False, 'abs'), (True, 'rel')):
        wins_d = wins_l = ties = 0
        for n in range(33):
            pts = [(x, nn) for (x, nn) in xs if nn == n and (x >= THETA0 if band == 'A1' else True)]
            if not pts:
                continue
            ed = el = Decimal(0)
            for (x, nn) in pts:
                r = ref[(x, nn)]
                ed = max(ed, errs(a[(x, nn)][1], r, rel))   # direct
                el = max(el, Decimal(lib[(x, nn)][1] if rel else lib[(x, nn)][0]))
            scale = max(ed, el)
            if scale == 0:
                ties += 1
            elif abs(ed - el) <= scale * Decimal('1e-12'):
                ties += 1
            elif ed < el:
                wins_d += 1
            else:
                wins_l += 1
        results.append((band, mname, wins_d, wins_l, ties))

for r in results:
    print('%s %s direct wins %d, libint2 wins %d, ties %d' % r)
print('total direct', sum(r[2] for r in results), 'libint2', sum(r[3] for r in results), 'ties', sum(r[4] for r in results))
