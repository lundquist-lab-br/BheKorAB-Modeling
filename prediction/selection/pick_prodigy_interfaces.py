"""Pick exemplar structures for the four interfaces, for Prodigy.

wedge  KorA-KorB, the interface the original restraints came from:
       requires all three restrained pairs within 5 A
       (KorA46-KorB59, KorA39-KorB54, KorA6-KorB60), ranked by contact count
KorAA  the KorA dimer in the same model
DS1    KorB-KorB joined through residues 1-24
DS2    KorB-KorB joined through residues 25-48

Writes protein-only two-chain PDBs. DS1/DS2 are truncated to residues 1-49 so the
DNA-binding domains cannot contaminate the oligomerisation interface, matching how
the earlier DS1/DS2 Prodigy numbers were obtained.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_no_DNA-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
WEDGE = [(46, 59), (39, 54), (6, 60)]      # (KorA resid, KorB resid)
OUT = 'prodigy_in'
os.makedirs(OUT, exist_ok=True)

def parse(path):
    rec = []
    for l in open(path):
        if l.startswith('ATOM  '):
            rec.append((l[21], int(l[22:26]), l[17:20].strip(), l[12:16].strip(),
                        float(l[30:38]), float(l[38:46]), float(l[46:54]), l))
    return rec

best = {'wedge': None, 'DS1': None, 'DS2': None}
for d in DIRS:
    for path in sorted(glob.glob(os.path.join(ROOT, d, '**', 'result_model_*.pdb'), recursive=True)):
        rec = parse(path)
        ch = np.array([r[0] for r in rec]); ri = np.array([r[1] for r in rec])
        rn = np.array([r[2] for r in rec])
        xyz = np.array([(r[4], r[5], r[6]) for r in rec])
        isd = np.isin(rn, NUC)
        chains = list(dict.fromkeys(ch))
        korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
        kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for a in kora:
            for b in korb:
                okpairs = 0
                for ra, rb in WEDGE:
                    p1 = X[a][R[a] == ra]; p2 = X[b][R[b] == rb]
                    if len(p1) and len(p2) and float(cKDTree(p2).query(p1)[0].min()) <= 5.0:
                        okpairs += 1
                if okpairs < 3:
                    continue
                n = sum(len(js) for js in T[a].query_ball_tree(T[b], 5.5))
                nlink = ndbd = 0
                for k, js in enumerate(T[b].query_ball_tree(T[a], 5.5)):
                    if 49 <= R[b][k] <= 60: nlink += len(js)
                    elif R[b][k] >= 61: ndbd += len(js)
                if best['wedge'] is None or n > best['wedge']['n']:
                    best['wedge'] = dict(path=path, dataset=d, model=m, a=a, b=b, n=n,
                                         n_linker=nlink, n_dbd=ndbd, pairs=okpairs)
        for b1, b2 in itertools.combinations(korb, 2):
            d1 = d2 = 0
            for k, js in enumerate(T[b1].query_ball_tree(T[b2], 4.5)):
                for j in js:
                    for r in (R[b1][k], R[b2][j]):
                        if r <= 24: d1 += 1
                        elif r <= 48: d2 += 1
            if d1 + d2 < 30:
                continue
            kind = 'DS1' if d1 > d2 else 'DS2'
            n = sum(len(js) for js in cKDTree(X[b1][R[b1] <= 49]).query_ball_tree(
                cKDTree(X[b2][R[b2] <= 49]), 5.5))
            if best[kind] is None or n > best[kind]['n']:
                best[kind] = dict(path=path, dataset=d, model=m, a=b1, b=b2, n=n)

for k, v in best.items():
    print(k, {kk: vv for kk, vv in v.items() if kk != 'path'})
    print('   ', os.path.relpath(v['path'], ROOT))

def write_pair(path, c1, c2, out, maxres=None):
    with open(out, 'w') as fh:
        for l in open(path):
            if l.startswith('ATOM  ') and l[21] in (c1, c2):
                if maxres and int(l[22:26]) > maxres:
                    continue
                fh.write(l)
        fh.write('END\n')

w = best['wedge']
write_pair(w['path'], w['a'], w['b'], os.path.join(OUT, 'wedge_KorA_KorB.pdb'))
# KorA dimer from the same model
rec = parse(w['path'])
ch = np.array([r[0] for r in rec]); ri = np.array([r[1] for r in rec])
rn = np.array([r[2] for r in rec])
isd = np.isin(rn, NUC)
kora = [c for c in dict.fromkeys(ch) if not isd[ch == c].any() and ri[ch == c].max() == 97]
if len(kora) >= 2:
    write_pair(w['path'], kora[0], kora[1], os.path.join(OUT, 'KorA_KorA.pdb'))
    print('KorA dimer chains', kora[0], kora[1], 'from the wedge model')
for k in ('DS1', 'DS2'):
    v = best[k]
    write_pair(v['path'], v['a'], v['b'], os.path.join(OUT, '%s_KorB_KorB_1-49.pdb' % k), maxres=49)
    write_pair(v['path'], v['a'], v['b'], os.path.join(OUT, '%s_KorB_KorB_full.pdb' % k))
pd.DataFrame([dict(interface=k, **{kk: vv for kk, vv in v.items() if kk != 'path'},
                   source=os.path.relpath(v['path'], ROOT)) for k, v in best.items()]
             ).to_csv('prodigy_sources.csv', index=False)
print('\nwrote', sorted(os.listdir(OUT)))
