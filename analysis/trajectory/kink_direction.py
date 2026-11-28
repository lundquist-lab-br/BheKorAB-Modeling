"""Bend direction of KorB helix 1, measured on the SMOOTHED HELIX AXIS.

A raw CA sits ~2.3 A off the helix axis and precesses every 3.6 residues, so a
bend direction taken from raw CA positions is dominated by helical phase.  Here
each axis point is the mean of CA i-2..i+2 (about 1.4 turns), which averages the
precession out.  Bend direction = axis point at the kink site minus the midpoint
of the first and last axis points.  Positive dot with the vector toward the
partner helix means each helix curves AROUND its partner (coiled-coil-like).
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np, pandas as pd, MDAnalysis as mda, os

LO, HI, SITE = 2, 24, 11
BASE = KORAB_DATA

def axpts(ca):                       # ca indexed LO..HI
    return np.array([ca[i - 2:i + 3].mean(0) for i in range(2, len(ca) - 2)]), LO + 2

def metrics(ca_a, ca_b):
    out = {}
    PA, off = axpts(ca_a); PB, _ = axpts(ca_b)
    vA = np.linalg.svd(PA - PA.mean(0))[2][0]
    vB = np.linalg.svd(PB - PB.mean(0))[2][0]
    out['crossing_deg'] = float(np.degrees(np.arccos(np.clip(abs(np.dot(vA, vB)), -1, 1))))
    out['antiparallel'] = bool(np.dot(vA, vB) < 0)
    for tag, P, Q in (('A', PA, PB), ('B', PB, PA)):
        i = SITE - off
        mid = 0.5 * (P[0] + P[-1])
        bend = P[i] - mid
        out['bow_%s' % tag] = float(np.linalg.norm(bend))
        if np.linalg.norm(bend) > 1e-6:
            bend = bend / np.linalg.norm(bend)
            toward = Q.mean(0) - P.mean(0)
            out['dot_%s' % tag] = float(np.dot(bend, toward / np.linalg.norm(toward)))
    return out

def ca_chains(path):
    out = {}
    for l in open(path):
        if l.startswith('ATOM  ') and l[12:16].strip() == 'CA':
            out.setdefault(l[21], {})[int(l[22:26])] = np.array(
                [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return out

rows = []
for path, label in (('composite_arriving.pdb', 'Boltz DS2 model200'),
                    ('ds1_nodna.pdb', 'Boltz DS1 model85')):
    cc = ca_chains(path)
    korb = [c for c in sorted(cc) if max(cc[c]) == 89]
    A = np.array([cc[korb[0]][i] for i in range(LO, HI + 1)])
    B = np.array([cc[korb[1]][i] for i in range(LO, HI + 1)])
    rows.append(dict(source=label, **metrics(A, B)))

for tag, dcd in (('r2', 'ds1_v4_kcl50_r2_prod.dcd'), ('r3', 'ds1_v4_kcl50_r3_prod.dcd')):
    u = mda.Universe(os.path.join(BASE, 'BheKorB_DS1_dimer_noDNA/strided_21nov/ds1_v4_kcl50_nowat.psf'),
                     os.path.join(BASE, 'BheKorB_DS1_dimer_noDNA/strided_21nov/' + dcd))
    sa = u.select_atoms('segid PROA and name CA and resid %d:%d' % (LO, HI))
    sb = u.select_atoms('segid PROB and name CA and resid %d:%d' % (LO, HI))
    for ts in u.trajectory:
        rows.append(dict(source='MD DS1 dimer ' + tag,
                         **metrics(sa.positions.astype(float), sb.positions.astype(float))))

d = pd.DataFrame(rows)
d.to_csv('kink_direction.csv', index=False)
print(d[d.source.str.startswith('Boltz')][
    ['source', 'crossing_deg', 'antiparallel', 'dot_A', 'dot_B', 'bow_A', 'bow_B']].round(2).to_string(index=False))
md = d[d.source.str.startswith('MD')]
print('\nMD, %d frames over two replicas:' % len(md))
print(md[['crossing_deg', 'dot_A', 'dot_B', 'bow_A', 'bow_B']]
      .describe(percentiles=[.05, .5, .95]).round(2).to_string())
print('\nantiparallel in %.0f%% of MD frames' % (100 * md.antiparallel.mean()))
print('bend points TOWARD the partner in %.0f%% of chain-frames'
      % (100 * np.mean(list(md.dot_A > 0) + list(md.dot_B > 0))))
