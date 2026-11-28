"""Map which face of the KorB DNA-binding domain each residue occupies, then rank the
KorA contacts made on the face OPPOSITE the AT-hook.

face angle for residue i = angle at the DBD centroid (61-89) between
    (centroid -> CA of i)  and  (centroid -> RGR centroid 66-68)
0 deg = same side as the hook, 180 deg = directly opposite.

Then, for KorA contacts to far-side residues only, report occupancy over all KorB
chains and the fraction of those chains whose hook is in the minor groove.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, collections
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_no_DNA-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}

def ang(u, v):
    c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, c)))))

face = collections.defaultdict(list)
tot = collections.Counter(); groove = collections.Counter()
nchain = 0
for d in DIRS:
    withdna = 'no_DNA' not in d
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
        if not korb or not kora:
            continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        A = {c: an[ch == c] for c in chains}
        ta = None
        if withdna and dna:
            accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
            if accm.any():
                ta = cKDTree(xyz[accm])
        for b in korb:
            sel = R[b] >= 61
            if sel.sum() < 10:
                continue
            dbdc = X[b][sel].mean(0)
            g = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(g):
                continue
            rgrc = g.mean(0)
            for i in range(61, 90):
                ca = X[b][(R[b] == i) & (A[b] == 'CA')]
                if len(ca):
                    face[i].append(ang(ca[0] - dbdc, rgrc - dbdc))
            if ta is None:
                continue
            nchain += 1
            ing = int(ta.query(g)[0].min() < 4.0)
            seen = set()
            for a in kora:
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = int(R[b][k])
                    if rb < 61:
                        continue
                    for j in js:
                        seen.add((rb, int(R[a][j])))
            for p in seen:
                tot[p] += 1
                if ing:
                    groove[p] += 1

fm = pd.DataFrame([{'resid': i, 'face_angle_mean': round(float(np.mean(v)), 1),
                    'face_angle_median': round(float(np.median(v)), 1), 'n': len(v)}
                   for i, v in sorted(face.items())])
fm.to_csv('dbd_face_map.csv', index=False)
print('DBD face map (0 = hook side, 180 = opposite). RGR is 66-68, Gly80 is the inter-helix turn.')
print(fm.to_string(index=False))
far = set(fm[fm.face_angle_median > 110].resid)
print('\nfar-side residues (median face angle > 110 deg): %s' % sorted(far))

rows = [dict(korb_resid=p[0], kora_resid=p[1], n_chains=n,
             frac=round(n / nchain, 4), groove_frac=round(groove[p] / n, 3),
             side='far' if p[0] in far else 'hook')
        for p, n in tot.items()]
pdf = pd.DataFrame(rows).sort_values('n_chains', ascending=False)
pdf.to_csv('dbd_face_pairs.csv', index=False)
print('\nKorB chains with DNA: %d' % nchain)
print('\nFAR-SIDE KorA contacts, n_chains >= 60, by groove compatibility:')
f = pdf[(pdf.side == 'far') & (pdf.n_chains >= 60)].sort_values('groove_frac', ascending=False)
print(f.head(18).to_string(index=False))
print('\n   worst far-side pairs:')
print(f.tail(6).to_string(index=False))
