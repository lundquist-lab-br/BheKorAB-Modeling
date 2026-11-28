import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
RES = list(range(16, 25)); SEL = [RES.index(r) for r in range(18, 23)]
for psf, rep, chains in (('cis_nowat.psf', 'cis_rep2', 'CD'), ('cis_nowat.psf', 'cis_rep1', 'C'),
                         ('straddle_nowat.psf', 'str_rep2', 'B')):
    u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
    for ch in chains:
        seg = 'PRO' + ch
        o = u.select_atoms(f'segid {seg} and name O and resid {RES[0]}:{RES[-1]}')
        n = u.select_atoms(f'segid {seg} and name N and resid {RES[0]+4}:{RES[-1]+4}')
        t, broken = [], []
        for i, ts in enumerate(u.trajectory):
            tt = 0.1 + 0.5*i
            if tt <= 10 or tt > 160 + 1e-6: continue
            d = np.linalg.norm(o.positions - n.positions, axis=1)
            t.append(tt); broken.append(bool((d[SEL] > 5.0).any()))
        t = np.array(t); b = np.array(broken)
        # first time it is broken in 8 of 10 consecutive frames and stays mostly broken after
        onset = None
        for k in range(len(b) - 10):
            if b[k:k+10].sum() >= 8 and b[k:].mean() > 0.6:
                onset = t[k]; break
        runs = []
        k = 0
        while k < len(b):
            if b[k]:
                j = k
                while j < len(b) and b[j]: j += 1
                if t[j-1] - t[k] >= 3.0: runs.append((round(t[k],1), round(t[j-1],1)))
                k = j
            else: k += 1
        print(f'{rep} {seg}: broken {b.mean()*100:.0f}% of frames, onset {onset}, '
              f'episodes>=3ns {runs[:6]}{" ..." if len(runs)>6 else ""}')
