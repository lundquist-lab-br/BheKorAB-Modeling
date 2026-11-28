"""Does the helix 1 kink survive simulation, or is it a prediction artefact?

Same measure as kink_helix1.py (max angle between the axis of CA 2..k and of
CA k..24) applied frame by frame to trajectories this project has already run:
the DS1 KorB dimer without DNA and the KorB tetramer on DNA.  The Boltz
ensemble median is 17.2 deg; an ideal straight helix would read near 0.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np, pandas as pd, MDAnalysis as mda, glob, os

BASE = KORAB_DATA
LO, HI = 2, 24

def axis(P):
    return np.linalg.svd(P - P.mean(0))[2][0]

def kink(ca):           # ca: (nres,3) for residues LO..HI
    best = 0.0; at = None
    for k in range(7, (HI - LO + 1) - 7):
        a, b = axis(ca[:k + 1]), axis(ca[k:])
        if np.dot(a, b) < 0: b = -b
        ang = float(np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1))))
        if ang > best: best, at = ang, k + LO
    return best, at

runs = [
    ('DS1 dimer, no DNA (v4 KCl r2)', 'BheKorB_DS1_dimer_noDNA/strided_21nov/ds1_v4_kcl50_nowat.psf',
     'BheKorB_DS1_dimer_noDNA/strided_21nov/ds1_v4_kcl50_r2_prod.dcd'),
    ('DS1 dimer, no DNA (v4 KCl r3)', 'BheKorB_DS1_dimer_noDNA/strided_21nov/ds1_v4_kcl50_nowat.psf',
     'BheKorB_DS1_dimer_noDNA/strided_21nov/ds1_v4_kcl50_r3_prod.dcd'),
    ('KorB tetramer + DNA (cis rep1)', 'BheKorB_tetramer_w_DNA/strided_21nov/cis_nowat.psf',
     'BheKorB_tetramer_w_DNA/strided_21nov/cis_rep1.dcd'),
]
rows = []
for label, psf, dcd in runs:
    p, d = os.path.join(BASE, psf), os.path.join(BASE, dcd)
    if not (os.path.exists(p) and os.path.exists(d)):
        print('missing:', label); continue
    u = mda.Universe(p, d)
    segs = sorted({s for s in u.atoms.segids})
    korb = [s for s in segs if len(u.select_atoms('segid %s and name CA' % s)) == 89]
    print('%s: %d frames, segids %s, KorB segs %s' % (label, len(u.trajectory), segs, korb))
    sels = {s: u.select_atoms('segid %s and name CA and resid %d:%d' % (s, LO, HI)) for s in korb}
    for ts in u.trajectory:
        for s, sel in sels.items():
            a, at = kink(sel.positions.astype(float))
            rows.append(dict(run=label, frame=ts.frame, seg=s, kink_deg=a, kink_at=at))

d = pd.DataFrame(rows)
d.to_csv('kink_in_md.csv', index=False)
print('\nhelix 1 kink along MD (deg)')
print(d.groupby('run').kink_deg.describe(percentiles=[.05, .5, .95]).round(1).to_string())
print('\nper chain:')
print(d.groupby(['run', 'seg']).kink_deg.agg(['mean', 'std', 'min', 'max']).round(1).to_string())
print('\nwhere the bend sits (residue):')
print(d.groupby('run').kink_at.apply(lambda s: s.value_counts(normalize=True).round(2).head(4).to_dict()).to_string())
# first vs last fifth, to see drift away from the predicted start
for r, g in d.groupby('run'):
    n = g.frame.max()
    early = g[g.frame <= n * 0.2].kink_deg.mean()
    late = g[g.frame >= n * 0.8].kink_deg.mean()
    print('%-32s first 20%% %.1f deg -> last 20%% %.1f deg' % (r, early, late))
