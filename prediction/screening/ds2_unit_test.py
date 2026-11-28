"""Is a DS2-joined KorA2:KorB2 complex a plausible ARRIVING UNIT?

Karl's model: the unit that reaches DNA is a KorA dimer carrying two KorB joined
through DS2, in which the two DNA-binding domains already point to opposite sides
("already swapped"). KorA's basic face docks the major groove, the complex then
rotates so both AT-hooks reach the minor groove, and DS1 interfaces then link
units into a filament.

Tested on the 2+2 ensembles (KorA2 + KorB2, with and without DNA), comparing
DS1-joined and DS2-joined KorB pairs on:

  1. does ONE KorA dimer contact BOTH KorB protomers (is the unit coherent)?
  2. hook_axis_deg: angle between the two DBD->RGR vectors. Near 180 deg means
     the two DBDs point oppositely, which is what 'already swapped' requires.
  3. with DNA: can KorA read the major groove while BOTH hooks sit in the minor
     groove of the SAME duplex? That is the state the model needs to be reachable.
  4. KorA net charge on its DNA-facing side, for the electrostatic-guidance claim.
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
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
MAJOR = {('DA', 'N7'), ('DA', 'N6'), ('DG', 'N7'), ('DG', 'O6'),
         ('DT', 'O4'), ('DT', 'C7'), ('DT', 'C5M'), ('DC', 'N4')}
READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
POS = {'ARG', 'LYS'}; NEG = {'ASP', 'GLU'}

def ang(u, v):
    c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, c)))))

rows = []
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
        if len(korb) < 2 or len(kora) < 2:
            continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        b1, b2 = korb[0], korb[1]
        d1 = d2 = 0
        for k, js in enumerate(T[b1].query_ball_tree(T[b2], 4.5)):
            for j in js:
                for r in (R[b1][k], R[b2][j]):
                    if r <= 24: d1 += 1
                    elif r <= 48: d2 += 1
        if d1 + d2 < 30:
            continue
        iface = 'DS1' if d1 > d2 else 'DS2'
        # 1. does the KorA dimer contact both KorB?
        a1, a2 = kora[0], kora[1]
        kaka = sum(len(js) for js in T[a1].query_ball_tree(T[a2], 4.5))
        grip = []
        for b in (b1, b2):
            n = sum(sum(len(js) for js in T[b].query_ball_tree(T[a], 4.5)) for a in (a1, a2))
            grip.append(n)
        # 2. DBD orientation
        g1 = X[b1][np.isin(R[b1], [66, 67, 68])]; g2 = X[b2][np.isin(R[b2], [66, 67, 68])]
        db1 = X[b1][R[b1] >= 61].mean(0); db2 = X[b2][R[b2] >= 61].mean(0)
        o = dict(dataset=d, model=m, iface=iface, korA_dimer_contacts=kaka,
                 grip_min=min(grip), grip_both=int(min(grip) >= 20),
                 hook_axis_deg=round(ang(g1.mean(0) - db1, g2.mean(0) - db2), 1))
        # 3. simultaneous readout
        if withdna and dna:
            accm = np.array([(r, a) in ACC for r, a in zip(rn, an)]) & np.isin(ch, dna)
            majm = np.array([(r, a) in MAJOR for r, a in zip(rn, an)]) & np.isin(ch, dna)
            ta = cKDTree(xyz[accm]) if accm.any() else None
            tm = cKDTree(xyz[majm]) if majm.any() else None
            hooks = sum(1 for g in (g1, g2) if ta is not None and len(g) and ta.query(g)[0].min() < 4.5)
            maj = 0
            if tm is not None:
                for a in (a1, a2):
                    p = xyz[(ch == a) & np.isin(ri, READFACE)]
                    if len(p):
                        maj += sum(len(x) for x in tm.query_ball_point(p, 4.0))
            o['hooks_engaged'] = hooks
            o['korA_major'] = maj
            o['simultaneous'] = int(hooks == 2 and maj >= 6)
        rows.append(o)

df = pd.DataFrame(rows)
df.to_csv('ds2_unit_test.csv', index=False)
nod = df[df.dataset.str.contains('no_DNA')]
wd = df[~df.dataset.str.contains('no_DNA')]
print('1. IS THE UNIT COHERENT (one KorA dimer gripping both KorB)?')
print(df.groupby('iface').agg(n=('model', 'size'),
                              korA_dimer_contacts=('korA_dimer_contacts', 'median'),
                              grips_both_pct=('grip_both', lambda s: round(100 * s.mean(), 1))).to_string())
print('\n2. DBD ORIENTATION (hook-axis angle; ~180 deg = DBDs point oppositely)')
print(df.groupby(['iface']).hook_axis_deg.agg(['size', 'mean', 'median']).round(1).to_string())
print('   no-DNA only:')
print(nod.groupby('iface').hook_axis_deg.agg(['size', 'median']).round(1).to_string())
print('\n3. WITH DNA: KorA reads the major groove AND both hooks in the minor groove')
if 'simultaneous' in wd:
    print(wd.groupby('iface').agg(n=('model', 'size'),
                                  both_hooks_pct=('hooks_engaged', lambda s: round(100 * (s == 2).mean(), 1)),
                                  korA_major_median=('korA_major', 'median'),
                                  simultaneous_pct=('simultaneous', lambda s: round(100 * s.mean(), 1))).to_string())
