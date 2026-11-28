"""Groove-conditional occupancy for ALL KorA-KorB contact pairs (linker 49-60 and
DBD 61-89), plus the baseline rate of AT-hook minor-groove engagement over every
KorB chain in the DNA-containing unconstrained ensembles.

The three pairs we actually restrained are Y46-Q59, I39-R54, S6-W60, i.e.
(KorB 59, KorA 46), (KorB 54, KorA 39), (KorB 60, KorA 6).
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, collections
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
RESTRAINED = {(59, 46), (54, 39), (60, 6)}

tot = collections.Counter(); groove = collections.Counter()
nchain = 0; ngroove = 0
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
        for b in korb:
            rgr = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(rgr):
                continue
            nchain += 1
            ing = int(ta.query(rgr)[0].min() < 4.0)
            ngroove += ing
            seen = set()
            for a in kora:
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = int(R[b][k])
                    if rb < 49:
                        continue
                    for j in js:
                        seen.add((rb, int(R[a][j])))
            for p in seen:
                tot[p] += 1
                if ing:
                    groove[p] += 1

rows = []
for p, n in tot.items():
    rows.append(dict(korb_resid=p[0], kora_resid=p[1],
                     region='linker' if p[0] <= 60 else 'DBD',
                     n_chains=n, frac_of_chains=round(n / nchain, 4),
                     groove_frac=round(groove[p] / n, 3),
                     restrained=int(p in RESTRAINED)))
df = pd.DataFrame(rows).sort_values('n_chains', ascending=False)
df.to_csv('kora_korb_pairs_groove.csv', index=False)
base = ngroove / nchain
print('KorB chains scanned: %d | baseline AT-hook in minor groove: %.1f%%' % (nchain, 100 * base))
print('\nTHE THREE PAIRS WE RESTRAINED:')
print(df[df.restrained == 1].to_string(index=False))
print('\nlinker pairs with n_chains >= 100, sorted by groove_frac:')
l = df[(df.region == 'linker') & (df.n_chains >= 100)].sort_values('groove_frac', ascending=False)
print(l.head(12).to_string(index=False))
print('   ... worst:')
print(l.tail(8).to_string(index=False))
print('\nDBD pairs with n_chains >= 100, best by groove_frac:')
b = df[(df.region == 'DBD') & (df.n_chains >= 100)].sort_values('groove_frac', ascending=False)
print(b.head(12).to_string(index=False))
