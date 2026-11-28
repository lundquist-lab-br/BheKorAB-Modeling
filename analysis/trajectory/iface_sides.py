import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, collections
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
u = mda.Universe(f'{D}/cis_nowat.psf', f'{D}/cis_rep1.dcd')
sel = {s: u.select_atoms(f'segid {s} and protein and not name H*') for s in ('PROA','PROB','PROC','PROD')}
for a, b, lab in (('PROB','PROC','DS1 (inner pair B-C)'), ('PROA','PROB','DS2 (A-B)')):
    ca, cb = collections.Counter(), collections.Counter(); n = 0
    for i, ts in enumerate(u.trajectory):
        t = 0.1 + 0.5*i
        if t <= 10 or t > 160: continue
        n += 1
        pr = capped_distance(sel[a].positions, sel[b].positions, 4.5, box=ts.dimensions, return_distances=False)
        ca.update(set(sel[a].resids[pr[:,0]])); cb.update(set(sel[b].resids[pr[:,1]]))
    A = sorted(r for r, c in ca.items() if c/n >= 0.90 and r <= 48)
    B = sorted(r for r, c in cb.items() if c/n >= 0.90 and r <= 48)
    print(f'{lab}: n={n}')
    print(f'   {a[-1]} side: {A}')
    print(f'   {b[-1]} side: {B}')
    print(f'   identical: {A == B};  shared {len(set(A)&set(B))} of {len(set(A)|set(B))}')
