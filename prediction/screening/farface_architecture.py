"""When KorA grips the far face of the DBD, is it still wedged under the DS1 cleft?

For every KorB chain in the DNA ensembles, classify the KorA engagement mode and
report, per mode: contacts to the linker 49-60, contacts to the DS1 half 1-24,
whether the partner KorB is DS1- or DS2-joined, and hook engagement.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
FAR = [(77, 28), (77, 24), (78, 24), (78, 55), (78, 54), (75, 54), (80, 85), (79, 85)]
WEDGE = [(60, 6), (54, 39), (59, 46)]

rows = []
for d in DIRS:
    for path in sorted(glob.glob(os.path.join(ROOT, d, '**', 'result_model_*.pdb'), recursive=True)):
        ch = []; ri = []; rn = []; an = []; xyz = []
        for l in open(path):
            if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
                ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
                an.append(l[12:16].strip())
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
        xyz = np.array(xyz, float)
        isd = np.isin(rn, NUC)
        chains = list(dict.fromkeys(ch))
        korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
        kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
        dna = [c for c in chains if isd[ch == c].all()]
        if not korb or not kora or not dna:
            continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
        if not accm.any():
            continue
        ta = cKDTree(xyz[accm])
        # KorB-KorB interface type for each chain
        itype = {}
        for b1, b2 in itertools.combinations(korb, 2):
            d1 = d2 = 0
            for k, js in enumerate(T[b1].query_ball_tree(T[b2], 4.5)):
                for j in js:
                    for r in (R[b1][k], R[b2][j]):
                        if r <= 24: d1 += 1
                        elif r <= 48: d2 += 1
            if d1 + d2 >= 30:
                t = 'DS1' if d1 > d2 else 'DS2'
                itype[b1] = itype.get(b1, t); itype[b2] = itype.get(b2, t)
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for b in korb:
            g = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(g):
                continue
            ing = int(ta.query(g)[0].min() < 4.0)
            best = None
            for a in kora:
                seen = set(); nlink = nds1 = ndbd = 0
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = int(R[b][k])
                    for j in js:
                        seen.add((rb, int(R[a][j])))
                    if 49 <= rb <= 60: nlink += len(js)
                    elif rb <= 24: nds1 += len(js)
                    elif rb >= 61: ndbd += len(js)
                nf = sum(p in seen for p in FAR); nw = sum(p in seen for p in WEDGE)
                cand = dict(n_far=nf, n_wedge=nw, n_link=nlink, n_ds1=nds1, n_dbd=ndbd)
                if best is None or (nf + nw, nlink + ndbd) > (best['n_far'] + best['n_wedge'],
                                                              best['n_link'] + best['n_dbd']):
                    best = cand
            mode = 'far' if best['n_far'] > 0 else ('wedge' if best['n_wedge'] > 0 else 'other')
            rows.append(dict(dataset=d, model=m, chain=b, mode=mode, rgr_in_groove=ing,
                             iface=itype.get(b, 'none'), **best))

df = pd.DataFrame(rows)
df.to_csv('farface_architecture.csv', index=False)
print('n chains %d' % len(df))
g = df.groupby('mode')
print(g.agg(n=('mode', 'size'), groove=('rgr_in_groove', 'mean'),
            linker_contacts=('n_link', 'median'), ds1_contacts=('n_ds1', 'median'),
            dbd_contacts=('n_dbd', 'median')).round(3).to_string())
print('\nKorB-KorB interface type by mode (row %):')
print(pd.crosstab(df['mode'], df.iface, normalize='index').round(3).to_string())
print('\nfraction of chains whose KorA touches the DS1 half (1-24) at all:')
print(df.groupby('mode').apply(lambda s: round(float((s.n_ds1 > 0).mean()), 3)).to_string())
