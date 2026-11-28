"""KorA-KorB interface mapping on the DNA-free ensembles, by KorB segment
(DS1 1-24, DS2 25-48, linker 49-60, DNA-binding domain 61-89).
Writes kab_nodna_interfaces.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import os
import glob
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from collections import Counter

B2 = KORAB_DATA + "/KorA/Boltz2"
D = f"{B2}/KorAx2_KorBx2_no_DNA-pdb-files"

def seg(r):
    return 'DS1' if r <= 24 else ('DS2' if r <= 48 else ('linker' if r <= 60 else 'DBD'))

def parse(p):
    ch = {}
    for l in open(p):
        if l.startswith('ATOM') and l[76:78].strip() != 'H':
            c = l[21]
            ch.setdefault(c, []).append((int(l[22:26]), l[17:20].strip(), l[12:16].strip(),
                float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return ch

rows = []
kbres = Counter()
kares = Counter()

for p in sorted(glob.glob(os.path.join(D, "result_model_*.pdb"))):
    ch = parse(p)
    mid = int(os.path.basename(p).split('_')[2])
    nres = {c: len({a[0] for a in v}) for c, v in ch.items()}
    A = [c for c in ch if nres[c] == 97]
    B = [c for c in ch if nres[c] == 89]
    if len(A) != 2 or len(B) != 2:
        continue
    xyz = {c: np.array([a[2:] for a in ch[c]]) for c in ch}
    res = {c: np.array([a[0] for a in ch[c]]) for c in ch}
    tr = {c: cKDTree(xyz[c]) for c in ch}
    r = {'model': mid}
    for a in A:
        for b in B:
            pairs = tr[a].query_ball_tree(tr[b], 4.5)
            n = sum(len(x) for x in pairs)
            r['n_' + a + b] = n
            if n:
                for i, js in enumerate(pairs):
                    if js:
                        kares[int(res[a][i])] += len(js)
                        for j in js:
                            kbres[int(res[b][j])] += 1
    r['korA_korB_contacts'] = sum(r['n_' + a + b] for a in A for b in B)
    r['bridging'] = int(any(r['n_' + a + B[0]] >= 5 and r['n_' + a + B[1]] >= 5 for a in A))
    pA = tr[A[0]].query_ball_tree(tr[A[1]], 4.5)
    r['korA_dimer_contacts'] = sum(len(x) for x in pA)
    pB = tr[B[0]].query_ball_tree(tr[B[1]], 4.5)
    r['korB_dimer_contacts'] = sum(len(x) for x in pB)
    segc = Counter()
    for i, js in enumerate(pB):
        if js:
            segc[seg(int(res[B[0]][i]))] += len(js)
            for j in js:
                segc[seg(int(res[B[1]][j]))] += 1
    r['korB_iface'] = max(segc, key=segc.get) if segc else 'none'
    r['korB_iface_DS1frac'] = round(segc['DS1'] / sum(segc.values()), 3) if segc else 0.0
    sc = Counter()
    for a in A:
        for b in B:
            for i, js in enumerate(tr[a].query_ball_tree(tr[b], 4.5)):
                for j in js:
                    sc[seg(int(res[b][j]))] += 1
    r['korA_site_on_korB'] = max(sc, key=sc.get) if sc else 'none'
    for k in ('DS1', 'DS2', 'linker', 'DBD'):
        r['kAonB_' + k] = sc[k]
    rows.append(r)

df = pd.DataFrame(rows)
m = pd.read_csv(KORAB_DATA + "/KorA/Boltz2/metrics_KorAx2_KorBx2_no_DNA.csv")
df = df.merge(m[['model', 'confidence_score', 'iptm']], on='model', how='left')
df.to_csv('kab_nodna_interfaces.csv', index=False)
print('models', len(df))
print('KorA-KorB contacts: median %.0f, zero in %d, >=50 in %d, >=100 in %d' % (
    df.korA_korB_contacts.median(), (df.korA_korB_contacts == 0).sum(),
    (df.korA_korB_contacts >= 50).sum(), (df.korA_korB_contacts >= 100).sum()))
print('KorA dimer contacts median %.0f ; KorB dimer contacts median %.0f' % (df.korA_dimer_contacts.median(), df.korB_dimer_contacts.median()))
print('KorB-KorB interface used:')
print(df.korB_iface.value_counts().to_string())
print('where KorA lands on KorB (dominant segment):')
print(df.korA_site_on_korB.value_counts().to_string())
tot = df[['kAonB_DS1', 'kAonB_DS2', 'kAonB_linker', 'kAonB_DBD']].sum()
print('segment share of pooled KorA-KorB contacts:')
print((tot / tot.sum()).round(3).to_string())
print(tot.to_string())
print('bridging models (one KorA touching both KorB):', int(df.bridging.sum()))
print('top KorB residues contacted by KorA:', ', '.join('%d(%d)' % (k, v) for k, v in kbres.most_common(15)))
print('top KorA residues contacting KorB:', ', '.join('%d(%d)' % (k, v) for k, v in kares.most_common(15)))
print('confidence all %.3f ; models with >=50 KorA-KorB contacts %.3f' % (
    df.confidence_score.mean(), df[df.korA_korB_contacts >= 50].confidence_score.mean()))