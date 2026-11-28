"""Buckle incidence across the no-DNA ensemble, on the project's own definitions.

Helix span is residues 2-36 (korb_inspect.tcl convention: 37+ is not helical in
any run of this project), NOT 2-24 - the buckle sits at 20-25, at the edge of
the shorter window, which is why a 2-24 scan cannot see it.

Buckled = BOTH diagnostic backbone hydrogen bonds open: O(20)-N(24) and
O(21)-N(25) beyond 3.5 A.  Reference values from the prior MD analysis:
2.77/3.00 A intact, 6.02/6.07 A fully buckled, bend 17.3 deg -> 47.1 deg.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re
import numpy as np, pandas as pd

ROOT = KORAB_DATA + "/KorA/Boltz2"
LO, HI = 2, 36

def parse(path):
    ca, O, N = {}, {}, {}
    for l in open(path):
        if not l.startswith('ATOM  '): continue
        ch, ri, an = l[21], int(l[22:26]), l[12:16].strip()
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if an == 'CA': ca.setdefault(ch, {})[ri] = (xyz, float(l[60:66]) if l[60:66].strip() else np.nan)
        elif an == 'O': O.setdefault(ch, {})[ri] = xyz
        elif an == 'N': N.setdefault(ch, {})[ri] = xyz
    return ca, O, N

def axis(P): return np.linalg.svd(P - P.mean(0))[2][0]

def analyse(ca, O, N):
    if max(ca) != 89: return None
    try: P = np.array([ca[i][0] for i in range(LO, HI + 1)])
    except KeyError: return None
    best, at = 0.0, None
    for k in range(LO + 7, HI - 6):
        a = axis(np.array([ca[i][0] for i in range(LO, k + 1)]))
        b = axis(np.array([ca[i][0] for i in range(k, HI + 1)]))
        if np.dot(a, b) < 0: b = -b
        ang = float(np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1))))
        if ang > best: best, at = ang, k
    def hb(i, j): return float(np.linalg.norm(O[i] - N[j])) if i in O and j in N else np.nan
    d1, d2 = hb(20, 24), hb(21, 25)
    worst = max([hb(i, i + 4) for i in range(LO, HI - 3) if not np.isnan(hb(i, i + 4))])
    return dict(bend_deg=round(best, 1), bend_at=at, hb_O20_N24=round(d1, 2), hb_O21_N25=round(d2, 2),
                buckled=bool(d1 > 3.5 and d2 > 3.5), worst_hb=round(worst, 2),
                plddt_2_36=round(float(np.nanmean([ca[i][1] for i in range(LO, HI + 1)])), 1))

rows = []
for path, label in (('composite_arriving.pdb', 'DS2 model200 donor'),
                    ('ds1_nodna.pdb', 'DS1 model85 donor')):
    ca, O, N = parse(path)
    for ch in sorted(ca):
        if ch in O and ch in N:
            r = analyse(ca[ch], O[ch], N[ch])
            if r: rows.append(dict(source=label, model=np.nan, chain=ch, **r))

for f in glob.glob(os.path.join(ROOT, 'KorAx2_KorBx2_no_DNA-pdb-files', '**', 'result_model_*.pdb'), recursive=True):
    m = re.search(r'result_model_(\d+)[_.]', os.path.basename(f))
    if not m: continue
    ca, O, N = parse(f)
    for ch in sorted(ca):
        if ch in O and ch in N:
            r = analyse(ca[ch], O[ch], N[ch])
            if r: rows.append(dict(source='no-DNA ensemble', model=int(m.group(1)), chain=ch, **r))

d = pd.DataFrame(rows)
d.to_csv('buckle_scan.csv', index=False)
don = d[d.source.str.contains('donor')]
ens = d[d.source == 'no-DNA ensemble']
print('MD donors, helix 2-36:')
print(don[['source', 'chain', 'bend_deg', 'bend_at', 'hb_O20_N24', 'hb_O21_N25', 'buckled', 'plddt_2_36']].to_string(index=False))
print('\nno-DNA ensemble: %d KorB chains, %d models' % (len(ens), ens.model.nunique()))
print('  buckled (both diagnostic bonds > 3.5 A): %d chains, %.1f%%' % (ens.buckled.sum(), 100 * ens.buckled.mean()))
print('  models with BOTH chains buckled: %d' % ens.groupby('model').buckled.all().sum())
print('\nbend angle by buckle state:')
print(ens.groupby('buckled').bend_deg.describe(percentiles=[.5]).round(1).to_string())
print('\npLDDT 2-36 by buckle state:')
print(ens.groupby('buckled').plddt_2_36.agg(['mean', 'std']).round(1).to_string())
