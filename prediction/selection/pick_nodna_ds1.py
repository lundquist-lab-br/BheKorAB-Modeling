"""Pick one DS1-joined model from the no-DNA KorAx2_KorBx2 ensemble and write the
three interfaces for Prodigy: KorA-KorB, KorA-KorA, KorB-KorB (DS1).

DS1 is judged by which half of the oligomerisation domain forms the KorB-KorB
interface. Among DS1 models the pick is the highest Boltz confidence; ties and
the KorA-KorB chain choice go to the largest interface.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DSET = 'KorAx2_KorBx2_no_DNA-pdb-files'
MET = os.path.join(ROOT, 'metrics_KorAx2_KorBx2_no_DNA.csv')
WEDGE = [(46, 59), (39, 54), (6, 60)]      # (KorA resid, KorB resid)
OUT = 'prodigy_nodna'
os.makedirs(OUT, exist_ok=True)

conf = {}
if os.path.exists(MET):
    m = pd.read_csv(MET)
    k = [c for c in m.columns if 'model' in c.lower()][0]
    cc = [c for c in m.columns if 'confidence' in c.lower()]
    if cc:
        for _, r in m.iterrows():
            g = re.search(r'(\d+)', str(r[k]))
            if g:
                conf[int(g.group(1))] = float(r[cc[0]])
print('confidence values loaded:', len(conf))

rows = []
for path in sorted(glob.glob(os.path.join(ROOT, DSET, '**', 'result_model_*.pdb'), recursive=True)):
    ch = []; ri = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  '):
            ch.append(l[21]); ri.append(int(l[22:26]))
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); xyz = np.array(xyz, float)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if ri[ch == c].max() == 89]
    kora = [c for c in chains if ri[ch == c].max() == 97]
    if len(korb) < 2 or len(kora) < 2:
        continue
    T = {c: cKDTree(xyz[ch == c]) for c in chains}
    R = {c: ri[ch == c] for c in chains}
    X = {c: xyz[ch == c] for c in chains}
    b1, b2 = korb[0], korb[1]
    d1 = d2 = 0
    for k, js in enumerate(T[b1].query_ball_tree(T[b2], 4.5)):
        for j in js:
            for r in (R[b1][k], R[b2][j]):
                if r <= 24: d1 += 1
                elif r <= 48: d2 += 1
    if d1 + d2 < 30 or d1 <= d2:
        continue                                   # keep DS1-joined only
    best_ab, best_n, best_pairs = None, -1, 0
    for a in kora:
        for b in korb:
            n = sum(len(js) for js in T[a].query_ball_tree(T[b], 5.5))
            pr = 0
            for ra, rb in WEDGE:
                p1 = X[a][R[a] == ra]; p2 = X[b][R[b] == rb]
                if len(p1) and len(p2) and float(cKDTree(p2).query(p1)[0].min()) <= 5.0:
                    pr += 1
            if n > best_n:
                best_ab, best_n, best_pairs = (a, b), n, pr
    m = int(re.search(r'result_model_(\d+)', path).group(1))
    rows.append(dict(model=m, path=path, ds1_contacts=d1, ds2_contacts=d2,
                     korA=best_ab[0], korB=best_ab[1], korAB_contacts=best_n,
                     wedge_pairs=best_pairs, korB_pair=(b1, b2), korA_pair=(kora[0], kora[1]),
                     confidence=conf.get(m, np.nan)))

df = pd.DataFrame(rows)
print('DS1-joined no-DNA models: %d of 500' % len(df))
df = df.sort_values(['confidence', 'korAB_contacts'], ascending=False)
print(df[['model', 'confidence', 'ds1_contacts', 'ds2_contacts', 'korAB_contacts', 'wedge_pairs']].head(5).to_string(index=False))
pick = df.iloc[0]
print('\npicked model %d (confidence %s, KorA %s - KorB %s, %d contacts, %d of 3 wedge pairs)'
      % (pick.model, pick.confidence, pick.korA, pick.korB, pick.korAB_contacts, pick.wedge_pairs))

def write_pair(path, c1, c2, out, maxres=None, rename=True):
    names = {c1: 'A', c2: 'B'} if rename else {c1: c1, c2: c2}
    with open(out, 'w') as fh:
        for l in open(path):
            if l.startswith('ATOM  ') and l[21] in (c1, c2):
                if maxres and int(l[22:26]) > maxres:
                    continue
                fh.write(l[:21] + names[l[21]] + l[22:])
        fh.write('END\n')

write_pair(pick.path, pick.korA, pick.korB, os.path.join(OUT, 'nodna_KorA_KorB.pdb'))
write_pair(pick.path, pick.korA_pair[0], pick.korA_pair[1], os.path.join(OUT, 'nodna_KorA_KorA.pdb'))
write_pair(pick.path, pick.korB_pair[0], pick.korB_pair[1], os.path.join(OUT, 'nodna_DS1_full.pdb'))
write_pair(pick.path, pick.korB_pair[0], pick.korB_pair[1], os.path.join(OUT, 'nodna_DS1_1-49.pdb'), maxres=49)
df.head(20).drop(columns=['path']).to_csv('prodigy_nodna_candidates.csv', index=False)
print('wrote', sorted(os.listdir(OUT)))
