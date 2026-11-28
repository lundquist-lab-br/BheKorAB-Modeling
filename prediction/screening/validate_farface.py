"""Is the groove-compatible far-face interface one coherent patch, and does selecting
it predict AT-hook engagement?

Far-face candidate pairs (KorB post-RGR helix-turn-helix face vs KorA):
    B77-A28, B77-A24, B78-A24, B78-A55, B78-A54, B75-A54, B80-A85, B79-A85
Checks:
  1. are KorA 24, 28, 54, 55, 85 mutually close (one surface patch)?
     and how far is each from KorA's DNA-reading face and from the wedge patch 6/39/46?
  2. groove rate conditional on satisfying k of the far-face pairs
  3. cross-tabulated against the wedge interface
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
FAR = [(77, 28), (77, 24), (78, 24), (78, 55), (78, 54), (75, 54), (80, 85), (79, 85)]
WEDGE = [(60, 6), (54, 39), (59, 46)]
PATCH = [24, 28, 54, 55, 85]
READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
WEDGEPATCH = [6, 39, 46]

rows = []
patchd = collections.defaultdict(list)
geom = collections.defaultdict(list)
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
        a0 = kora[0]
        cen = {i: X[a0][R[a0] == i].mean(0) for i in set(PATCH + READFACE + WEDGEPATCH)
               if (R[a0] == i).any()}
        for i, j in itertools.combinations(PATCH, 2):
            if i in cen and j in cen:
                patchd[(i, j)].append(float(np.linalg.norm(cen[i] - cen[j])))
        pc = np.mean([cen[i] for i in PATCH if i in cen], axis=0)
        rf = np.mean([cen[i] for i in READFACE if i in cen], axis=0)
        wp = np.mean([cen[i] for i in WEDGEPATCH if i in cen], axis=0)
        geom['patch_to_readface'].append(float(np.linalg.norm(pc - rf)))
        geom['patch_to_wedge'].append(float(np.linalg.norm(pc - wp)))
        geom['wedge_to_readface'].append(float(np.linalg.norm(wp - rf)))
        for b in korb:
            g = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(g):
                continue
            ing = int(ta.query(g)[0].min() < 4.0)
            bf = bw = 0
            for a in kora:
                seen = set()
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = int(R[b][k])
                    for j in js:
                        seen.add((rb, int(R[a][j])))
                bf = max(bf, sum(p in seen for p in FAR))
                bw = max(bw, sum(p in seen for p in WEDGE))
            rows.append(dict(dataset=d, model=m, chain=b, rgr_in_groove=ing, n_far=bf, n_wedge=bw))

df = pd.DataFrame(rows)
df.to_csv('farface_validation.csv', index=False)
print('KorA far-face patch geometry (residues 24, 28, 54, 55, 85), medians over %d models:'
      % len(geom['patch_to_readface']))
for k, v in sorted(patchd.items()):
    print('   A%-3d - A%-3d  %5.1f A' % (k[0], k[1], float(np.median(v))))
for k in ['patch_to_readface', 'patch_to_wedge', 'wedge_to_readface']:
    print('   %-20s %5.1f A' % (k, float(np.median(geom[k]))))
print('\nKorB chains: %d | baseline groove %.1f%%' % (len(df), 100 * df.rgr_in_groove.mean()))
print('\nfar-face interface (B75-80 vs A24/28/54/55/85):')
for k in range(0, 5):
    s = df[df.n_far >= k]
    if len(s):
        print('   >= %d of 8 pairs: n=%4d (%4.1f%%)  groove %.1f%%'
              % (k, len(s), 100 * len(s) / len(df), 100 * s.rgr_in_groove.mean()))
print('\ncross-tab with the wedge interface:')
print(df.groupby([df.n_far > 0, df.n_wedge > 0]).rgr_in_groove.agg(['size', 'mean']).round(3).to_string())
