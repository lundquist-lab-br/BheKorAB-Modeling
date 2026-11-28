"""Composite 'arriving state': a DS2-joined KorA2:KorB2 complex placed on DNA by
superposing its KorA dimer onto the KorA dimer of the best KorA+20bp model.

donor A (geometry of the complex): best DS2-joined KorAB dimer, no DNA
donor B (DNA placement)          : best clash-free KorA dimer + 20 bp kor box

The KorA dimer of donor A is fitted onto the KorA dimer of donor B (CA atoms,
both chains, both chain-order mappings tried). The transform is then applied to
the whole of donor A, and the DNA of donor B is carried across unchanged.

Reported: fit RMSD, which mapping won, and any clash the transplanted KorB makes
with the DNA, since the point of the construct is that KorB starts OFF the DNA.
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

# ---- donor A: best DS2 KorAB dimer, no DNA
u = pd.read_csv('ds2_unit_test.csv')
nod = u[u.dataset.str.contains('no_DNA') & (u.iface == 'DS2') & (u.grip_both == 1)]
met = pd.read_csv(os.path.join(ROOT, 'metrics_KorAx2_KorBx2_no_DNA.csv'))
k = [c for c in met.columns if 'model' in c.lower()][0]
met['model'] = met[k].astype(str).str.extract(r'(\d+)').astype(int)
nod = nod.merge(met[['model', 'confidence_score']], on='model')
nod = nod.sort_values('confidence_score', ascending=False)
print('DS2 no-DNA candidates (grip both): %d; top five:' % len(nod))
print(nod[['model', 'confidence_score', 'hook_axis_deg', 'korA_dimer_contacts']].head().to_string(index=False))
mA = int(nod.iloc[0].model)
pathA = [h for h in glob.glob(os.path.join(ROOT, 'KorAx2_KorBx2_no_DNA-pdb-files', '**',
                                           'result_model_%d*.pdb' % mA), recursive=True)
         if re.search(r'result_model_%d[_.]' % mA, os.path.basename(h))][0]

# ---- donor B: best clash-free KorA dimer + 20 bp
sel = pd.read_csv(os.path.join(ROOT, 'selected_23nov/KorA_dimer_major_groove/KorAx2_DNA/selection_tier1_clash_free.csv'))
mB = int(sel.iloc[0].model)
pathB = sel.iloc[0].path
if not os.path.exists(pathB):
    pathB = [h for h in glob.glob(os.path.join(ROOT, 'KorAx2_DNA_Seubert-20bp-pdb-files', '**',
                                               'result_model_%d*.pdb' % mB), recursive=True)
             if re.search(r'result_model_%d[_.]' % mB, os.path.basename(h))][0]
print('\ndonor A (DS2 KorAB, no DNA): model %d  %s' % (mA, os.path.basename(pathA)))
print('donor B (KorA2 + 20 bp)    : model %d  %s  conf %.3f iptm %.3f major %d'
      % (mB, os.path.basename(pathB), sel.iloc[0].confidence_score, sel.iloc[0].iptm, sel.iloc[0].major_total))

recA = load(pathA); recB = load(pathB)
chA, korbA, koraA, _ = roles(recA)
chB, _, koraB, dnaB = roles(recB)
print('donor A chains: KorB %s KorA %s | donor B: KorA %s DNA %s' % (korbA, koraA, koraB, dnaB))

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
print('\nKorA dimer fit: %s -> %s, %d CA, RMSD %.2f A' % (koraA, list(perm), n, rms))

# apply to all of donor A
newxyz = {}
for i, r in enumerate(recA):
    newxyz[i] = (np.array(r['xyz']) - Pm) @ R + Qm

# clash check: transplanted KorB vs donor B DNA
dnaxyz = np.array([r['xyz'] for r in recB if r['ch'] in dnaB])
td = cKDTree(dnaxyz)
korb_idx = [i for i, r in enumerate(recA) if r['ch'] in korbA]
kb = np.array([newxyz[i] for i in korb_idx])
dmin = float(td.query(kb)[0].min())
nclash = int((td.query(kb)[0] < 2.0).sum())
kora_idx = [i for i, r in enumerate(recA) if r['ch'] in koraA]
ka = np.array([newxyz[i] for i in kora_idx])
print('transplanted KorB closest approach to DNA: %.2f A (%d atoms under 2.0 A)' % (dmin, nclash))
print('transplanted KorA closest approach to DNA: %.2f A' % float(td.query(ka)[0].min()))

# write composite: KorB A,B ; KorA C,D ; DNA E,F
out = 'composite_arriving.pdb'
remap = {}
for j, c in enumerate(korbA): remap[c] = 'AB'[j]
for j, c in enumerate(koraA): remap[c] = 'CD'[j]
remapB = {c: 'EF'[j] for j, c in enumerate(dnaB)}
with open(out, 'w') as fh:
    fh.write('REMARK  composite arriving state\n')
    fh.write('REMARK  KorB(A,B)+KorA(C,D) from %s model %d (DS2-joined, no DNA)\n' % ('KorAx2_KorBx2_no_DNA', mA))
    fh.write('REMARK  DNA(E,F) and KorA placement from KorAx2_DNA_Seubert-20bp model %d\n' % mB)
    fh.write('REMARK  KorA dimer superposed, %d CA, RMSD %.2f A\n' % (n, rms))
    nat = 0
    for i, r in enumerate(recA):
        if r['ch'] not in remap:
            continue
        nat += 1
        x, y, z = newxyz[i]
        l = r['line']
        fh.write('%s%5d%s%s%s%8.3f%8.3f%8.3f%s' % (l[:6], nat, l[11:21], remap[r['ch']], l[22:30], x, y, z, l[54:]))
    for r in recB:
        if r['ch'] not in remapB:
            continue
        nat += 1
        l = r['line']
        fh.write('%s%5d%s%s%s' % (l[:6], nat, l[11:21], remapB[r['ch']], l[22:]))
    fh.write('END\n')
print('\nwrote %s (%d atoms)' % (out, nat))

# ---- overlay of the two KorA dimers alone, for conformational comparison
ov = 'kora_dimer_overlay.pdb'
ovmapA = {c: 'AB'[j] for j, c in enumerate(koraA)}      # from the DS2 KorAB complex
ovmapB = {c: 'CD'[j] for j, c in enumerate(perm)}       # from the KorA+DNA model
with open(ov, 'w') as fh:
    fh.write('REMARK  KorA dimer overlay after superposition\n')
    fh.write('REMARK  chains A,B = KorA dimer from the DS2 KorAB complex (no DNA), model %d\n' % mA)
    fh.write('REMARK  chains C,D = KorA dimer bound to the 20 bp kor box, model %d\n' % mB)
    fh.write('REMARK  chains E,F = that DNA, for reference\n')
    fh.write('REMARK  superposition on %d CA, RMSD %.2f A\n' % (n, rms))
    k = 0
    for i, r in enumerate(recA):
        if r['ch'] not in ovmapA:
            continue
        k += 1
        x, y, z = newxyz[i]
        l = r['line']
        fh.write('%s%5d%s%s%s%8.3f%8.3f%8.3f%s' % (l[:6], k, l[11:21], ovmapA[r['ch']], l[22:30], x, y, z, l[54:]))
    for r in recB:
        if r['ch'] in ovmapB:
            k += 1
            l = r['line']
            fh.write('%s%5d%s%s%s' % (l[:6], k, l[11:21], ovmapB[r['ch']], l[22:]))
    for r in recB:
        if r['ch'] in remapB:
            k += 1
            l = r['line']
            fh.write('%s%5d%s%s%s' % (l[:6], k, l[11:21], remapB[r['ch']], l[22:]))
    fh.write('END\n')
print('wrote %s (%d atoms): A,B = KorA from the DS2 complex; C,D = KorA on DNA; E,F = DNA' % (ov, k))

# ---- where do the two KorA conformations differ?
dev = []
for ca, cb in zip(koraA, perm):
    ma = {r['ri']: newxyz[i] for i, r in enumerate(recA) if r['ch'] == ca and r['an'] == 'CA'}
    mb = ca_map(recB, cb)
    for i in sorted(set(ma) & set(mb)):
        dev.append(dict(chain_pair='%s/%s' % (ca, cb), resid=i,
                        dev_A=float(np.linalg.norm(ma[i] - mb[i]))))
dv = pd.DataFrame(dev)
dv.to_csv('kora_conformational_change.csv', index=False)
per = dv.groupby('resid').dev_A.mean()
print('\nper-residue CA deviation between the two KorA conformations (mean over both chains):')
print('  overall mean %.2f A, max %.2f A at residue %d' % (per.mean(), per.max(), per.idxmax()))
top = per.sort_values(ascending=False).head(12)
print('  largest deviations: %s' % ', '.join('%d:%.1f' % (i, v) for i, v in top.items()))
READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
WEDGE = [6, 39, 46]
print('  DNA-reading face %s : mean %.2f A' % (READFACE, per.reindex(READFACE).dropna().mean()))
print('  KorB-wedge face  %s        : mean %.2f A' % (WEDGE, per.reindex(WEDGE).dropna().mean()))
print('  dimer core 69,81                       : mean %.2f A' % per.reindex([69, 81]).dropna().mean())
