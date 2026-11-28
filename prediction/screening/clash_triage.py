"""Triage the sub-2.0 A contacts in the v0_allwedge models that have all four
AT-hooks in the minor groove.

Each clashing atom pair is classified as
  motif      involves KorB residues 66-68 (the RGR AT-hook)
  backbone   involves a protein backbone atom (N, CA, C, O) or a DNA backbone
             atom (P, OP1, OP2, O3', O5', C3', C4', C5')
  peripheral side-chain / base atoms only
A model is rescuable by restrained minimisation if every clash is peripheral;
a motif or backbone clash means the geometry the model asserts is the problem.
"""
import glob, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
BB_PROT = {'N', 'CA', 'C', 'O', 'OXT'}
BB_DNA = {'P', 'OP1', 'OP2', "O3'", "O5'", "C3'", "C4'", "C5'", 'O1P', 'O2P'}
DIR = 'ens/korab_tet_v0_allwedge_100'

d = pd.read_csv('check_tet_v0_allwedge.csv')
models = sorted(d[d.rgr_engaged == 4].model.astype(int))
print('four-hook v0 models: %d -> %s' % (len(models), models))

rows = []
detail = []
for m in models:
    p = glob.glob('%s/**/result_model_%d.pdb' % (DIR, m), recursive=True)
    if not p:
        continue
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(p[0]):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
    xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    t = cKDTree(xyz)
    pr = np.array(sorted(t.query_pairs(2.0)), dtype=int).reshape(-1, 2)
    same = (ch[pr[:, 0]] == ch[pr[:, 1]]) & (np.abs(ri[pr[:, 0]] - ri[pr[:, 1]]) <= 1)
    pr = pr[~same]
    nmotif = nbb = nper = 0
    worst = 9.9
    for i, j in pr:
        dist = float(np.linalg.norm(xyz[i] - xyz[j]))
        worst = min(worst, dist)
        korb_i = (not isd[i]) and ri[i] <= 89 and (ch[i] in 'ABCD')
        korb_j = (not isd[j]) and ri[j] <= 89 and (ch[j] in 'ABCD')
        motif_bb_i = korb_i and 66 <= ri[i] <= 68 and an[i] in BB_PROT
        motif_bb_j = korb_j and 66 <= ri[j] <= 68 and an[j] in BB_PROT
        bb_i = (an[i] in BB_PROT and not isd[i]) or (an[i] in BB_DNA and isd[i])
        bb_j = (an[j] in BB_PROT and not isd[j]) or (an[j] in BB_DNA and isd[j])
        # hard only when BOTH partners are immovable backbone; a side chain can relax
        kind = ('motif' if (motif_bb_i or motif_bb_j) and (bb_i and bb_j)
                else ('backbone' if (bb_i and bb_j) else 'peripheral'))
        if kind == 'motif': nmotif += 1
        elif kind == 'backbone': nbb += 1
        else: nper += 1
        detail.append(dict(model=m, kind=kind, dist_A=round(dist, 2),
                           atom1='%s%d%s.%s' % (ch[i], ri[i], rn[i], an[i]),
                           atom2='%s%d%s.%s' % (ch[j], ri[j], rn[j], an[j])))
    n = len(pr)
    rows.append(dict(model=m, n_clashes=n, worst_A=round(worst, 2) if n else np.nan,
                     motif=nmotif, backbone=nbb, peripheral=nper,
                     verdict='clash-free' if n == 0 else
                             ('rescuable' if nmotif == 0 and nbb == 0 else
                              ('motif clash' if nmotif else 'backbone clash'))))

r = pd.DataFrame(rows).sort_values(['verdict', 'n_clashes'])
r.to_csv('v0_clash_triage.csv', index=False)
pd.DataFrame(detail).to_csv('v0_clash_detail.csv', index=False)
print()
print(r.to_string(index=False))
print()
print(r.verdict.value_counts().to_string())
usable = r[r.verdict.isin(['clash-free', 'rescuable'])]
print('\nmodel-56-like and usable (clash-free or rescuable by restrained minimisation): %d of %d'
      % (len(usable), len(r)))
print(list(usable.model.astype(int)))
