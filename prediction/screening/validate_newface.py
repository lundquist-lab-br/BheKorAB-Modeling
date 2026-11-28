"""Do the groove-compatible KorA-KorB pairs describe ONE coherent interface?

Candidate set (KorA C-terminal tail against the KorB linker/DBD junction):
    B58-A92, B58-A93, B57-A91, B57-A90, B60-A92, B61-A93
Current restrained set (the wedge face):
    B60-A6, B54-A39, B59-A46

Reports the baseline minor-groove rate, how often each set co-occurs within the same
KorB chain, and the groove rate conditional on satisfying k of the pairs.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools, collections
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
NEW = [(58, 92), (58, 93), (57, 91), (57, 90), (60, 92), (61, 93)]
OLD = [(60, 6), (54, 39), (59, 46)]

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
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for b in korb:
            rgr = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(rgr):
                continue
            ing = int(ta.query(rgr)[0].min() < 4.0)
            # best single KorA partner per criterion: count pairs satisfied per KorA chain
            bestnew = bestold = 0
            for a in kora:
                seen = set()
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = int(R[b][k])
                    for j in js:
                        seen.add((rb, int(R[a][j])))
                bestnew = max(bestnew, sum(p in seen for p in NEW))
                bestold = max(bestold, sum(p in seen for p in OLD))
            rows.append(dict(dataset=d, model=m, chain=b, rgr_in_groove=ing,
                             n_new=bestnew, n_old=bestold))

df = pd.DataFrame(rows)
df.to_csv('newface_validation.csv', index=False)
print('KorB chains with DNA: %d' % len(df))
print('BASELINE minor-groove engagement over all chains: %.1f%%' % (100 * df.rgr_in_groove.mean()))
print()
print('candidate C-terminal-tail interface (B57-61 vs A90-93):')
for k in range(0, 5):
    s = df[df.n_new >= k]
    if len(s):
        print('   >= %d of 6 pairs present: n=%4d chains (%4.1f%%)  groove %.1f%%'
              % (k, len(s), 100 * len(s) / len(df), 100 * s.rgr_in_groove.mean()))
print()
print('current restrained wedge interface (B54/59/60 vs A6/39/46):')
for k in range(0, 4):
    s = df[df.n_old >= k]
    if len(s):
        print('   >= %d of 3 pairs present: n=%4d chains (%4.1f%%)  groove %.1f%%'
              % (k, len(s), 100 * len(s) / len(df), 100 * s.rgr_in_groove.mean()))
print()
print('do the two interfaces co-occur?')
print(pd.crosstab(df.n_new > 0, df.n_old > 0).to_string())
print()
print('groove rate by combination:')
print(df.groupby([df.n_new > 0, df.n_old > 0]).rgr_in_groove.agg(['size', 'mean']).round(3).to_string())
