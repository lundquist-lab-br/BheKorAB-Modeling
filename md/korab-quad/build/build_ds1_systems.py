"""Build the two DS1 counterparts of the arriving-state pair.

donor A (complex geometry) : Boltz-2 model 85 of KorAx2_KorBx2_no_DNA.
    Chosen by ds1_donor_screen.py, which superposed the 25 most confident
    DS1 grip-both models onto donor B and scored the placement.  Ranking by
    confidence alone picks model 275, which drives KorA's Met1/Ile2 backbone
    into the DNA phosphates (10 backbone-backbone contacts under 2.0 A); it
    is the worst placer in the set.  Model 85 has NO hard clash, the closest
    KorA-dimer fit to the DNA-bound conformation (3.18 A against 4.8-6.1 A
    for the rest, so the least strain), the highest ipTM of any DS1
    grip-both model (0.915), and the tightest KorA grip on both KorB
    protomers (322 contacts).  Its confidence, 0.749, sits inside the narrow
    0.746-0.766 band spanned by the whole candidate set, and this project
    has already established that Boltz confidence does not track geometric
    quality.  hook-axis 46.5 deg: the DBDs are NOT swapped.
donor B (DNA placement)    : Boltz-2 model 225 of KorAx2_DNA_Seubert-20bp, the
    same duplex donor used for the DS2 arriving state, so the two DNA systems
    differ only in the KorB-KorB join.

Outputs
    ds1_nodna.pdb         chains A,B = KorB, C,D = KorA, untransformed
    composite_ds1_dna.pdb the same complex placed on the duplex by superposing
                          its KorA dimer on donor B's, DNA carried across
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
NUC = ['DA', 'DG', 'DT', 'DC']
MA, MB = 85, 225

def load(path):
    rec = []
    for l in open(path):
        if l.startswith('ATOM  '):
            rec.append(dict(line=l, ch=l[21], ri=int(l[22:26]), rn=l[17:20].strip(),
                            an=l[12:16].strip(),
                            xyz=(float(l[30:38]), float(l[38:46]), float(l[46:54]))))
    return rec

def roles(rec):
    ch = {}
    for r in rec:
        ch.setdefault(r['ch'], []).append(r)
    korb = [c for c, v in ch.items() if v[0]['rn'] not in NUC and max(x['ri'] for x in v) == 89]
    kora = [c for c, v in ch.items() if v[0]['rn'] not in NUC and max(x['ri'] for x in v) == 97]
    dna = [c for c, v in ch.items() if all(x['rn'] in NUC for x in v)]
    return ch, sorted(korb), sorted(kora), sorted(dna)

def ca_map(rec, chain):
    return {r['ri']: np.array(r['xyz']) for r in rec if r['ch'] == chain and r['an'] == 'CA'}

def kabsch(P, Q):
    Pm, Qm = P.mean(0), Q.mean(0)
    V, S, W = np.linalg.svd((P - Pm).T @ (Q - Qm))
    d = np.sign(np.linalg.det(V @ W))
    R = V @ np.diag([1, 1, d]) @ W
    rms = float(np.sqrt((((P - Pm) @ R - (Q - Qm)) ** 2).sum(1).mean()))
    return R, Pm, Qm, rms

def find(folder, m):
    return [h for h in glob.glob(os.path.join(ROOT, folder, '**', 'result_model_%d*.pdb' % m),
                                 recursive=True)
            if re.search(r'result_model_%d[_.]' % m, os.path.basename(h))][0]

pathA = find('KorAx2_KorBx2_no_DNA-pdb-files', MA)
pathB = find('KorAx2_DNA_Seubert-20bp-pdb-files', MB)
print('donor A (DS1 KorAB, no DNA): model %d  %s' % (MA, os.path.basename(pathA)))
print('donor B (KorA2 + 20 bp)    : model %d  %s' % (MB, os.path.basename(pathB)))

recA = load(pathA); recB = load(pathB)
chA, korbA, koraA, _ = roles(recA)
chB, _, koraB, dnaB = roles(recB)
print('donor A chains: KorB %s KorA %s | donor B: KorA %s DNA %s' % (korbA, koraA, koraB, dnaB))

# ---- confirm the join really is DS1 and not DS2 --------------------------
def seg_atoms(rec, ch, lo, hi):
    return np.array([r['xyz'] for r in rec if r['ch'] == ch and lo <= r['ri'] <= hi
                     and not r['an'].startswith('H')])
for lab, lo, hi in (('DS1', 1, 24), ('DS2', 25, 48)):
    a = seg_atoms(recA, korbA[0], lo, hi); b = seg_atoms(recA, korbA[1], lo, hi)
    n = sum(len(x) for x in cKDTree(b).query_ball_point(a, 4.0))
    print('  donor A KorB-KorB %s contacts under 4.0 A: %d' % (lab, n))

# ---- 1. DNA-free: write the complex as is --------------------------------
remap = {}
for j, c in enumerate(korbA): remap[c] = 'AB'[j]
for j, c in enumerate(koraA): remap[c] = 'CD'[j]
with open('ds1_nodna.pdb', 'w') as fh:
    fh.write('REMARK  DS1-joined KorA2:KorB2, no DNA\n')
    fh.write('REMARK  KorB(A,B)+KorA(C,D) from KorAx2_KorBx2_no_DNA model %d\n' % MA)
    nat = 0
    for r in recA:
        if r['ch'] not in remap: continue
        nat += 1
        l = r['line']
        fh.write('%s%5d%s%s%s' % (l[:6], nat, l[11:21], remap[r['ch']], l[22:]))
    fh.write('END\n')
print('\nwrote ds1_nodna.pdb (%d atoms)' % nat)

# ---- 2. on the duplex: superpose the KorA dimer onto donor B -------------
best = None
for perm in itertools.permutations(koraB):
    P = []; Q = []
    for ca, cb in zip(koraA, perm):
        ma, mb = ca_map(recA, ca), ca_map(recB, cb)
        common = sorted(set(ma) & set(mb))
        P += [ma[i] for i in common]; Q += [mb[i] for i in common]
    P = np.array(P); Q = np.array(Q)
    R, Pm, Qm, rms = kabsch(P, Q)
    if best is None or rms < best[0]:
        best = (rms, R, Pm, Qm, perm, len(P))
rms, R, Pm, Qm, perm, n = best
print('KorA dimer fit: %s -> %s, %d CA, RMSD %.2f A' % (koraA, list(perm), n, rms))

newxyz = {i: (np.array(r['xyz']) - Pm) @ R + Qm for i, r in enumerate(recA)}
dnaxyz = np.array([r['xyz'] for r in recB if r['ch'] in dnaB])
td = cKDTree(dnaxyz)
for lab, chs in (('KorB', korbA), ('KorA', koraA)):
    idx = [i for i, r in enumerate(recA) if r['ch'] in chs]
    q = td.query(np.array([newxyz[i] for i in idx]))[0]
    print('transplanted %s closest approach to DNA: %.2f A  (%d atoms <2.0, %d <2.5)'
          % (lab, q.min(), int((q < 2.0).sum()), int((q < 2.5).sum())))
# per-protomer, since DS1 hooks point the same way
for j, c in enumerate(korbA):
    idx = [i for i, r in enumerate(recA) if r['ch'] == c]
    q = td.query(np.array([newxyz[i] for i in idx]))[0]
    print('   KorB chain %s -> %s : closest %.2f A' % (c, 'AB'[j], q.min()))

remapB = {c: 'EF'[j] for j, c in enumerate(dnaB)}
with open('composite_ds1_dna.pdb', 'w') as fh:
    fh.write('REMARK  DS1-joined KorA2:KorB2 placed on the 20 bp kor box\n')
    fh.write('REMARK  KorB(A,B)+KorA(C,D) from KorAx2_KorBx2_no_DNA model %d (DS1-joined)\n' % MA)
    fh.write('REMARK  DNA(E,F) and KorA placement from KorAx2_DNA_Seubert-20bp model %d\n' % MB)
    fh.write('REMARK  KorA dimer superposed, %d CA, RMSD %.2f A\n' % (n, rms))
    nat = 0
    for i, r in enumerate(recA):
        if r['ch'] not in remap: continue
        nat += 1
        x, y, z = newxyz[i]; l = r['line']
        fh.write('%s%5d%s%s%s%8.3f%8.3f%8.3f%s' % (l[:6], nat, l[11:21], remap[r['ch']], l[22:30], x, y, z, l[54:]))
    for r in recB:
        if r['ch'] not in remapB: continue
        nat += 1
        l = r['line']
        fh.write('%s%5d%s%s%s' % (l[:6], nat, l[11:21], remapB[r['ch']], l[22:]))
    fh.write('END\n')
print('wrote composite_ds1_dna.pdb (%d atoms)' % nat)
