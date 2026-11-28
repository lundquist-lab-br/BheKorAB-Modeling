import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import sys, os; sys.path.insert(0, 'ana')
import MDAnalysis as mda, numpy as np, pandas as pd, collections, warnings
from MDAnalysis.lib.distances import capped_distance, distance_array
from times import ds1_times
warnings.filterwarnings('ignore')
HOST = KORAB_DATA + "/BheKorB_DS1_dimer_noDNA/strided_23nov"
NEW = os.path.abspath('ds1new')
RUNS = {
 'v3 KCl rep1':   (HOST,'ds1_v3_kcl50_nowat.psf','ds1_v3_kcl50_r1_prod.dcd'),
 'v4 KCl rep1':   (NEW,'ds1_v4_kcl50_r1_nowat.psf','ds1_v4_kcl50_r1_prod.dcd'),
 'v4 KCl rep2':   (HOST,'ds1_v4_kcl50_nowat.psf','ds1_v4_kcl50_r2_prod.dcd'),
 'v4 KCl rep3':   (HOST,'ds1_v4_kcl50_nowat.psf','ds1_v4_kcl50_r3_prod.dcd'),
 'v3 KCl+Mg rep1':(HOST,'ds1_v3_mg10_nowat.psf','ds1_v3_mg10_r1_prod.dcd'),
 'v4 KCl+Mg rep1':(NEW,'ds1_v4_mg10_r1_nowat.psf','ds1_v4_mg10_r1_prod.dcd'),
 'v4 KCl+Mg rep2':(HOST,'ds1_v4_mg10_nowat.psf','ds1_v4_mg10_r2_prod.dcd'),
 'v4 KCl+Mg rep3':(HOST,'ds1_v4_mg10_nowat.psf','ds1_v4_mg10_r3_prod.dcd'),
}
bd = pd.read_csv('korb_ds1_bend_timeseries.csv')

print('=== late-window bend, mean over the last 20 ns vs the whole run')
for r in RUNS:
    for p in 'AB':
        d = bd[(bd.run == r) & (bd.protomer == p)]
        late = d[d.t_ns > 120].bend_deg
        print(f'  {r:15s} {p}  whole {d[d.t_ns>10].bend_deg.mean():5.1f}  '
              f'last20ns {late.mean():5.1f}  max_last20 {late.max():5.1f}')

print('\n=== interface of the DS1 dimer in RESIDUE pairs (same criterion as the tetramer)')
for r in ('v4 KCl rep1', 'v4 KCl+Mg rep1'):
    Dd, psf, dcd = RUNS[r]
    u = mda.Universe(f'{Dd}/{psf}', f'{Dd}/{dcd}')
    A = u.select_atoms('segid PROA and protein and not name H*')
    B = u.select_atoms('segid PROB and protein and not name H*')
    t = ds1_times(r); keep = t <= 140.0 + 1e-4
    cnt = collections.Counter(); npairs = []; n = 0
    for i, ts in enumerate(u.trajectory):
        if not keep[i] or t[i] <= 10: continue
        n += 1
        pr = capped_distance(A.positions, B.positions, 4.5, box=ts.dimensions, return_distances=False)
        npairs.append(len(pr))
        cnt.update({(int(A.resids[x]), int(B.resids[y])) for x, y in pr})
    core = [k for k, v in cnt.items() if v/n >= 0.90]
    uniq = {tuple(sorted(k)) for k in core}
    print(f'  {r}: {np.mean(npairs):.0f} heavy-atom pairs per frame (range {min(npairs)}-{max(npairs)}), '
          f'{len(core)} residue pairs above 90% -> {len(uniq)} distinct')

print('\n=== contacts that appear with the fold-back, v4 KCl+Mg rep1 protomer A')
Dd, psf, dcd = RUNS['v4 KCl+Mg rep1']
u = mda.Universe(f'{Dd}/{psf}', f'{Dd}/{dcd}')
A = u.select_atoms('segid PROA and protein and not name H*')
t = ds1_times('v4 KCl+Mg rep1'); keep = t <= 140.0 + 1e-4
res = A.resids; name = {int(a.resid): a.resname for a in u.select_atoms('segid PROA and name CA')}
early, late, ne, nl = collections.Counter(), collections.Counter(), 0, 0
for i, ts in enumerate(u.trajectory):
    if not keep[i]: continue
    pr = capped_distance(A.positions, A.positions, 4.5, box=ts.dimensions, return_distances=False)
    s = {(int(res[x]), int(res[y])) for x, y in pr if int(res[y]) - int(res[x]) > 8}
    if t[i] <= 8: early.update(s); ne += 1
    elif t[i] > 110: late.update(s); nl += 1
E = {k for k, v in early.items() if v/ne >= 0.8}
L = {k for k, v in late.items() if v/nl >= 0.8}
new = sorted(L - E)
print(f'  {ne} early frames, {nl} late frames; {len(new)} long-range contacts present late but not early')
aa = lambda r_: f'{mda.lib.util.convert_aa_code(name[r_])}{r_}'
for k in new: print('   ', aa(k[0]), '-', aa(k[1]))
