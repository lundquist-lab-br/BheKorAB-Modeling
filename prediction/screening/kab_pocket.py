"""Geometry of the cleft formed at a DS1 pair: its width, which residues line it
and whether a KorA dimer occupies it. Writes kab_pocket.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import os, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree

B2 = KORAB_DATA + "/KorA/Boltz2"
DNAFACE = {4, 27, 50, 51, 52, 56, 58, 59, 60, 63}   # AF3 KorA DNA interface

def parse(p):
    ch = {}
    for l in open(p):
        if l.startswith('ATOM') and l[76:78].strip() != 'H':
            c = l[21]; ch.setdefault(c, []).append((int(l[22:26]), l[17:20].strip(), l[12:16].strip(),
                float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return ch

def roles(ch):
    nres = {c: len({a[0] for a in v}) for c, v in ch.items()}
    A = [c for c in ch if nres[c] == 97]; B = [c for c in ch if nres[c] == 89]
    D = [c for c in ch if any(a[1] in ('DA', 'DT', 'DG', 'DC') for a in ch[c])]
    return A, [b for b in B if b not in D], D

def arrs(ch, c):
    return (np.array([a[3:] for a in ch[c]]), np.array([a[0] for a in ch[c]]))

rows = []
for tag, D in [('no_DNA', f"{B2}/KorAx2_KorBx2_no_DNA-pdb-files"),
               ('20bp', f"{B2}/KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files"),
               ('40bp', f"{B2}/KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files")]:
    for p in sorted(glob.glob(os.path.join(D, "result_model_*.pdb"))):
        ch = parse(p); A, B, DN = roles(ch)
        if len(A) != 2 or len(B) != 2: continue
        mid = int(os.path.basename(p).split('_')[2])
        X = {c: arrs(ch, c)[0] for c in ch}; R = {c: arrs(ch, c)[1] for c in ch}
        T = {c: cKDTree(X[c]) for c in ch}
        r = {'set': tag, 'model': mid}
        # KorB dimer interface: DS1 if dominated by res<=24
        pB = T[B[0]].query_ball_tree(T[B[1]], 4.5)
        ds1 = ds2 = 0
        for i, js in enumerate(pB):
            for j in js:
                for rr in (R[B[0]][i], R[B[1]][j]):
                    if rr <= 24: ds1 += 1
                    elif rr <= 48: ds2 += 1
        r['korB_iface'] = 'DS1' if ds1 > ds2 else ('DS2' if ds2 > 0 else 'none')
        # does KorA contact the linker (49-60) of BOTH KorB protomers?
        lk = []
        for b in B:
            n = 0
            for a in A:
                for i, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
                    n += sum(1 for j in js if 49 <= R[b][j] <= 60)
            lk.append(n)
        r['linker_both'] = int(min(lk) >= 5); r['lk_min'] = min(lk); r['lk_max'] = max(lk)
        # DNA-binding face of KorA: used for KorB?
        faceB = 0; tot = 0
        for a in A:
            for b in B:
                for i, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
                    if js:
                        tot += len(js)
                        if R[a][i] in DNAFACE: faceB += len(js)
        r['korAkorB_contacts'] = tot; r['frac_via_DNAface'] = round(faceB / tot, 3) if tot else np.nan
        # geometry: angle at KorA dimer centroid between DNA-face centroid and KorB-contact centroid
        allA = np.vstack([X[a] for a in A]); allAr = np.concatenate([R[a] for a in A])
        cA = allA.mean(0); cface = allA[np.isin(allAr, list(DNAFACE))].mean(0)
        cB = np.vstack([X[b] for b in B]).mean(0)
        v1 = cface - cA; v2 = cB - cA
        r['angle_face_vs_korB'] = round(float(np.degrees(np.arccos(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2)))), 1)
        # distance from KorA dimer centroid to the DS1 interface centroid (res 1-24 of both KorB)
        ds1xyz = np.vstack([X[b][R[b] <= 24] for b in B])
        r['d_korA_to_DS1'] = round(float(np.linalg.norm(cA - ds1xyz.mean(0))), 1)
        if DN:
            dxyz = np.vstack([X[c] for c in DN]); td = cKDTree(dxyz)
            # min distance of DS1 core (1-24) of each KorB to DNA
            mins = [float(td.query(X[b][R[b] <= 24])[0].min()) for b in B]
            r['DS1_core_to_DNA_min'] = round(min(mins), 1)
            r['d_korAcentroid_to_DNAaxis'] = round(float(td.query(cA[None, :])[0][0]), 1)
            # is KorA between the two KorB DBD footprints along DNA?
            u, s, vt = np.linalg.svd(dxyz - dxyz.mean(0)); ax = vt[0]
            def proj(pt): return float(np.dot(pt - dxyz.mean(0), ax))
            fb = []
            for b in B:
                sel = X[b][(R[b] >= 61)]
                d, _ = td.query(sel); near = sel[d < 6.0]
                fb.append(proj(near.mean(0)) if len(near) else np.nan)
            r['korA_proj'] = round(proj(cA), 1); r['korB1_proj'] = round(fb[0], 1) if fb[0] == fb[0] else np.nan
            r['korB2_proj'] = round(fb[1], 1) if fb[1] == fb[1] else np.nan
            if fb[0] == fb[0] and fb[1] == fb[1]:
                r['korA_between'] = int(min(fb) < proj(cA) < max(fb))
        rows.append(r)

df = pd.DataFrame(rows)
df.to_csv('kab_pocket.csv', index=False)
for tag, g in df.groupby('set'):
    print('===', tag, len(g))
    print(' KorB dimer interface:', g.korB_iface.value_counts().to_dict())
    print(' KorA contacts linker of BOTH protomers: %d/%d (%.0f%%)' % (g.linker_both.sum(), len(g), 100 * g.linker_both.mean()))
    print(' fraction of KorA-KorB contacts made via the KorA DNA-binding face: median %.3f' % g.frac_via_DNAface.median())
    print(' angle(DNA-face vs KorB) median %.0f deg' % g.angle_face_vs_korB.median())
    print(' KorA centroid to DS1-interface centroid: median %.1f A' % g.d_korA_to_DS1.median())
    for sub, gg in g.groupby('korB_iface'):
        print('   [%s] n=%d linker_both %.0f%%  d_to_DS1 %.1f A' % (sub, len(gg), 100 * gg.linker_both.mean(), gg.d_korA_to_DS1.median()))
    if 'DS1_core_to_DNA_min' in g and g.DS1_core_to_DNA_min.notna().any():
        print(' DS1 core(1-24) min distance to DNA: median %.1f A, under 5 A in %d/%d models' % (
            g.DS1_core_to_DNA_min.median(), (g.DS1_core_to_DNA_min < 5).sum(), len(g)))
        print(' KorA centroid between the two KorB DBD footprints along DNA: %d/%d' % (
            g.korA_between.sum(skipna=True), g.korA_between.notna().sum()))