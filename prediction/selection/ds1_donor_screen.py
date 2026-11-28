"""Among the high-confidence DS1 grip-both models, which places onto the kor box
with the mildest overlap?  Confidence alone chose model 275, whose KorA dimer
drives its Met1/Ile2 backbone into the DNA phosphates (11 backbone-backbone
contacts).  Here every candidate is superposed on donor B exactly as in the
composite build and scored by:
    fit RMSD, KorB closest approach (should stay OFF the DNA),
    hard clashes = BOTH partners backbone, and total atoms under 2.0 A.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
NUC = ['DA', 'DG', 'DT', 'DC']
BBP = {'N', 'CA', 'C', 'O', 'OXT'}
BBD = {'P', 'OP1', 'OP2', "O5'", "C5'", "C4'", "C3'", "O3'"}

def load(p):
    return [dict(ch=l[21], ri=int(l[22:26]), rn=l[17:20].strip(), an=l[12:16].strip(),
                 xyz=(float(l[30:38]), float(l[38:46]), float(l[46:54])))
            for l in open(p) if l.startswith('ATOM  ')]

def roles(rec):
    ch = {}
    for r in rec: ch.setdefault(r['ch'], []).append(r)
    korb = sorted(c for c, v in ch.items() if v[0]['rn'] not in NUC and max(x['ri'] for x in v) == 89)
    kora = sorted(c for c, v in ch.items() if v[0]['rn'] not in NUC and max(x['ri'] for x in v) == 97)
    dna = sorted(c for c, v in ch.items() if all(x['rn'] in NUC for x in v))
    return korb, kora, dna

def ca(rec, c): return {r['ri']: np.array(r['xyz']) for r in rec if r['ch'] == c and r['an'] == 'CA'}

def kabsch(P, Q):
    Pm, Qm = P.mean(0), Q.mean(0)
    V, S, W = np.linalg.svd((P - Pm).T @ (Q - Qm))
    R = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ W))]) @ W
    return R, Pm, Qm, float(np.sqrt((((P - Pm) @ R - (Q - Qm)) ** 2).sum(1).mean()))

def find(folder, m):
    return [h for h in glob.glob(os.path.join(ROOT, folder, '**', 'result_model_%d*.pdb' % m), recursive=True)
            if re.search(r'result_model_%d[_.]' % m, os.path.basename(h))][0]

recB = load(find('KorAx2_DNA_Seubert-20bp-pdb-files', 225))
_, koraB, dnaB = roles(recB)
dnaA = [r for r in recB if r['ch'] in dnaB and not r['an'].startswith('H')]
tD = cKDTree(np.array([r['xyz'] for r in dnaA]))

u = pd.read_csv(host_path) if False else pd.read_csv('ds2_unit_test.csv')
nd = u[u.dataset.str.contains('no_DNA') & (u.iface == 'DS1') & (u.grip_both == 1)]
met = pd.read_csv(os.path.join(ROOT, 'metrics_KorAx2_KorBx2_no_DNA.csv'))
met['model'] = met['model'].astype(int)
nd = nd.merge(met[['model', 'confidence_score', 'iptm']], on='model').sort_values(
    'confidence_score', ascending=False).head(25)

rows = []
for _, c in nd.iterrows():
    m = int(c.model)
    recA = load(find('KorAx2_KorBx2_no_DNA-pdb-files', m))
    korbA, koraA, _ = roles(recA)
    if len(koraA) != 2 or len(korbA) != 2: continue
    best = None
    for perm in itertools.permutations(koraB):
        P, Q = [], []
        for x, y in zip(koraA, perm):
            ma, mb = ca(recA, x), ca(recB, y)
            com = sorted(set(ma) & set(mb))
            P += [ma[i] for i in com]; Q += [mb[i] for i in com]
        R, Pm, Qm, rms = kabsch(np.array(P), np.array(Q))
        if best is None or rms < best[3]: best = (R, Pm, Qm, rms, perm)
    R, Pm, Qm, rms, perm = best
    heavy = [r for r in recA if not r['an'].startswith('H')]
    new = {id(r): (np.array(r['xyz']) - Pm) @ R + Qm for r in heavy}
    kb = np.array([new[id(r)] for r in heavy if r['ch'] in korbA])
    ka = [r for r in heavy if r['ch'] in koraA]
    qk, ik = tD.query(np.array([new[id(r)] for r in ka]))
    hard = sum(1 for r, d, j in zip(ka, qk, ik)
               if d < 2.0 and r['an'] in BBP and dnaA[j]['an'] in BBD)
    rows.append(dict(model=m, confidence=round(float(c.confidence_score), 3),
                     iptm=round(float(c.iptm), 3), hook_axis=c.hook_axis_deg,
                     grip_min=int(c.grip_min), fit_rmsd=round(rms, 2),
                     korB_min_dna=round(float(cKDTree(np.array([r['xyz'] for r in dnaA])).query(kb)[0].min()), 2),
                     kora_sub20=int((qk < 2.0).sum()), hard_bb=hard))

r = pd.DataFrame(rows).sort_values(['hard_bb', 'kora_sub20', 'fit_rmsd'])
r.to_csv('ds1_donor_screen.csv', index=False)
print(r.to_string(index=False))
