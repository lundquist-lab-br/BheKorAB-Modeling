"""Does KorA contact the far side of the KorB DNA-binding domain, and would anchoring
there point the AT-hook at the DNA?

Surveys the UNCONSTRAINED Boltz ensembles. For every KorB chain that touches a KorA
chain through its DBD (residues 61-89):
  - record every residue-residue contact pair (heavy atom <= 4.5 A)
  - face_angle = angle at the DBD centroid between (-> RGR 66-68) and (-> KorA patch)
                 ~180 deg means KorA sits on the opposite side from the AT-hook
  - when DNA is present: is that chain's RGR in the minor groove (<4 A to N3/O2)?
    and does the KorA patch point away from the DNA (as the linker patch does)?
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, sys, collections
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

pairs = collections.Counter()
kora_res = collections.Counter()
korb_res = collections.Counter()
rows = []
nmod = 0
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
        if not korb or not kora:
            continue
        nmod += 1
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        if dna:
            dxyz = xyz[np.isin(ch, dna)]
            td = cKDTree(dxyz)
            accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
            ta = cKDTree(xyz[accm]) if accm.any() else None
            c0 = dxyz.mean(0)
            ax = np.linalg.svd(dxyz - c0, full_matrices=False)[2][0]; ax /= np.linalg.norm(ax)
            s = (dxyz - c0) @ ax; lo, hi = s.min(), s.max()
        else:
            td = ta = None
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for b in korb:
            dbd = (R[b] >= 61)
            if dbd.sum() < 5:
                continue
            dbdc = X[b][dbd].mean(0)
            rgr = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(rgr):
                continue
            rgrc = rgr.mean(0)
            for a in kora:
                hits = []
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = R[b][k]
                    if rb < 61:
                        continue
                    for j in js:
                        hits.append((rb, int(R[a][j])))
                if len(hits) < 5:
                    continue
                for rb, ra in hits:
                    pairs[(rb, ra)] += 1
                    korb_res[rb] += 1
                    kora_res[ra] += 1
                patch = np.array([X[a][R[a] == ra].mean(0) for _, ra in set(hits)]).mean(0)
                o = dict(dataset=d, model=m, korb=b, kora=a, ncontacts=len(hits),
                         face_angle=round(ang(rgrc - dbdc, patch - dbdc), 1),
                         dbd_resids=' '.join(str(x) for x in sorted({rb for rb, _ in hits})),
                         kora_resids=' '.join(str(x) for x in sorted({ra for _, ra in hits})))
                if td is not None:
                    o['rgr_minor_groove'] = int(ta is not None and ta.query(rgr)[0].min() < 4.0)
                    o['rgr_to_dna_A'] = round(float(td.query(rgr)[0].min()), 2)
                    t = float((dbdc - c0) @ ax); t = max(lo, min(hi, t))
                    tgt = c0 + t * ax
                    o['patch_vs_dna_deg'] = round(ang(patch - dbdc, tgt - dbdc), 1)
                rows.append(o)

df = pd.DataFrame(rows)
df.to_csv('dbd_kora_interface.csv', index=False)
pd.DataFrame([{'korb_resid': k[0], 'kora_resid': k[1], 'n': v} for k, v in pairs.most_common()]
             ).to_csv('dbd_kora_pairs.csv', index=False)
print('models scanned %d | DBD-KorA interface instances %d (in %d models)'
      % (nmod, len(df), df.model.nunique() if len(df) else 0))
print('\ntop KorB DBD residues:', korb_res.most_common(12))
print('top KorA residues    :', kora_res.most_common(12))
print('\ntop 20 pairs (KorB resid, KorA resid, n):')
for k, v in pairs.most_common(20):
    print('   B%-3d  A%-3d  %d' % (k[0], k[1], v))
print('\nface angle RGR vs KorA patch, from the DBD centroid:')
print(df.face_angle.describe().round(1).to_string())
print('   %% > 120 deg (KorA on the far side from the hook): %.0f%%' % (100 * (df.face_angle > 120).mean()))
if 'rgr_minor_groove' in df:
    w = df.dropna(subset=['rgr_minor_groove'])
    print('\nwith DNA present, n=%d interface instances' % len(w))
    print('   RGR in minor groove while KorA holds the DBD: %.1f%%' % (100 * w.rgr_minor_groove.mean()))
    print('   RGR to DNA median %.2f A' % w.rgr_to_dna_A.median())
    print('   KorA patch direction vs DNA, median %.1f deg' % w.patch_vs_dna_deg.median())
    hi = w[w.face_angle > 120]
    print('   restricted to far-side interfaces (n=%d): RGR in groove %.1f%%, RGR to DNA median %.2f A'
          % (len(hi), 100 * hi.rgr_minor_groove.mean() if len(hi) else float('nan'),
             hi.rgr_to_dna_A.median() if len(hi) else float('nan')))
