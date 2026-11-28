"""Do the two AT-hooks of a KorB dimer point in opposite directions, and is that a
bridging geometry or a defect?

For every KorB-KorB pair in the Boltz ensembles, classified DS1 or DS2 by which
half of the oligomerisation domain forms the interface:
  sep_A        distance between the two RGR centroids
  diverge_deg  angle between (core centroid -> RGR_1) and (core centroid -> RGR_2);
               180 deg = hooks on exactly opposite sides
  hook_axis_deg angle between the two (DBD centroid -> RGR centroid) vectors
With DNA present, additionally:
  both_in_groove  are BOTH hooks within 4 A of a minor-groove acceptor
  axial_sep_A     separation of the two hooks measured along the DNA helical axis
  same_side       do both hooks sit on the same side of the duplex axis (dot > 0)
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
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}

def ang(u, v):
    c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, c)))))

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
        dna = [c for c in chains if isd[ch == c].all()]
        if len(korb) < 2:
            continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        if dna:
            dxyz = xyz[np.isin(ch, dna)]
            c0 = dxyz.mean(0)
            ax = np.linalg.svd(dxyz - c0, full_matrices=False)[2][0]; ax /= np.linalg.norm(ax)
            accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
            ta = cKDTree(xyz[accm]) if accm.any() else None
        else:
            ta = None
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for b1, b2 in itertools.combinations(korb, 2):
            d1 = d2 = 0
            for k, js in enumerate(T[b1].query_ball_tree(T[b2], 4.5)):
                for j in js:
                    for r in (R[b1][k], R[b2][j]):
                        if r <= 24: d1 += 1
                        elif r <= 48: d2 += 1
            if d1 + d2 < 30:
                continue
            iface = 'DS1' if d1 > d2 else 'DS2'
            g1 = X[b1][np.isin(R[b1], [66, 67, 68])]
            g2 = X[b2][np.isin(R[b2], [66, 67, 68])]
            if not len(g1) or not len(g2):
                continue
            r1, r2 = g1.mean(0), g2.mean(0)
            core = np.vstack([X[b1][R[b1] <= 48], X[b2][R[b2] <= 48]]).mean(0)
            db1 = X[b1][R[b1] >= 61].mean(0); db2 = X[b2][R[b2] >= 61].mean(0)
            o = dict(dataset=d, model=m, iface=iface,
                     sep_A=round(float(np.linalg.norm(r1 - r2)), 1),
                     diverge_deg=round(ang(r1 - core, r2 - core), 1),
                     hook_axis_deg=round(ang(r1 - db1, r2 - db2), 1))
            if ta is not None:
                i1 = float(ta.query(g1)[0].min()) < 4.0
                i2 = float(ta.query(g2)[0].min()) < 4.0
                o['both_in_groove'] = int(i1 and i2)
                o['n_in_groove'] = int(i1) + int(i2)
                o['axial_sep_A'] = round(abs(float((r1 - c0) @ ax - (r2 - c0) @ ax)), 1)
                p1 = (r1 - c0) - ((r1 - c0) @ ax) * ax
                p2 = (r2 - c0) - ((r2 - c0) @ ax) * ax
                o['same_side'] = int(float(np.dot(p1, p2)) > 0)
                o['radial_angle_deg'] = round(ang(p1, p2), 1)
            rows.append(o)

df = pd.DataFrame(rows)
df.to_csv('hook_divergence.csv', index=False)
nod = df[df.dataset.str.contains('no_DNA')]
wd = df[~df.dataset.str.contains('no_DNA')]
print('pairs: %d total (%d no-DNA, %d with DNA)' % (len(df), len(nod), len(wd)))
for nm, s in [('NO DNA', nod), ('WITH DNA', wd)]:
    print('\n=== %s' % nm)
    for ifc in ['DS1', 'DS2']:
        t = s[s.iface == ifc]
        if not len(t):
            continue
        print('  %s n=%d | hook separation median %.1f A | divergence median %.1f deg (%.0f%% > 120 deg) | hook-axis angle median %.1f deg'
              % (ifc, len(t), t.sep_A.median(), t.diverge_deg.median(),
                 100 * (t.diverge_deg > 120).mean(), t.hook_axis_deg.median()))
        if 'both_in_groove' in t and t.both_in_groove.notna().any():
            print('       both hooks in groove %.1f%% | one hook %.1f%% | neither %.1f%%'
                  % (100 * (t.n_in_groove == 2).mean(), 100 * (t.n_in_groove == 1).mean(),
                     100 * (t.n_in_groove == 0).mean()))
            b = t[t.both_in_groove == 1]
            if len(b):
                print('       when both engage: axial separation median %.1f A, same side of axis %.0f%%, radial angle median %.1f deg'
                      % (b.axial_sep_A.median(), 100 * b.same_side.mean(), b.radial_angle_deg.median()))
