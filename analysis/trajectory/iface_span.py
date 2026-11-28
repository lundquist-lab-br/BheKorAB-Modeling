import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, collections
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
NS_PER_FRAME = 0.5; TMAX = 160.0; TMIN = 10.0
PAIRS = [('PROA','PROB'), ('PROB','PROC'), ('PROC','PROD')]
for arch, psf, reps in (('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
                        ('alternating','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])):
    occ = {p: collections.Counter() for p in PAIRS}; nfr = 0
    for rep in reps:
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*') for s in ('PROA','PROB','PROC','PROD')}
        for i, ts in enumerate(u.trajectory):
            t = 0.1 + NS_PER_FRAME * i
            if t <= TMIN or t > TMAX + 1e-6: continue
            nfr += 1
            for a, b in PAIRS:
                pr = capped_distance(sel[a].positions, sel[b].positions, 4.5,
                                     box=ts.dimensions, return_distances=False)
                r = set(sel[a].resids[pr[:, 0]]) | set(sel[b].resids[pr[:, 1]])
                occ[(a, b)].update(r)
    print(f'--- {arch}, {nfr} frames pooled over 3 replicas')
    for p in PAIRS:
        core = sorted(r for r, n in occ[p].items() if n / nfr >= 0.90)
        olig = [r for r in core if r <= 48]
        print(f'  {p[0][-1]}-{p[1][-1]}: {len(core)} residues >=90% of frames; '
              f'oligomerisation region {min(olig)}-{max(olig)} ({len(olig)} residues) '
              f'{olig}')
        if max(core) > 48:
            print(f'       also {sorted(r for r in core if r > 48)} (DNA-binding domain contacts)')
