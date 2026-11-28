"""Retention referenced to the end of equilibration, as the Methods state."""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, pandas as pd, warnings
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMAX, DT, NRES = 160.0, 0.5, 89
IF = [('PROA','PROB','DS2 A-B'), ('PROB','PROC','DS1 B-C'), ('PROC','PROD','DS2 C-D')]
SYS = [('cis','cis_nowat.psf','cis_eq.pdb',['cis_rep1','cis_rep2','cis_rep3']),
       ('straddle','straddle_nowat.psf','str_eq.pdb',['str_rep1','str_rep2','str_rep3'])]
def pairs(u, a, b, box):
    sa = u.select_atoms(f'segid {a} and protein and not name H*')
    sb = u.select_atoms(f'segid {b} and protein and not name H*')
    pr = capped_distance(sa.positions, sb.positions, 4.5, box=box, return_distances=False)
    return {(int(sa.resids[x]), int(sb.resids[y])) for x, y in pr}
rows = []
for sysname, psf, eqpdb, reps in SYS:
    ue = mda.Universe(f'{D}/{psf}', f'{D}/{eqpdb}')
    ref = {l: pairs(ue, a, b, ue.dimensions) for a, b, l in IF}
    print(sysname, 'reference pairs', {l: len(v) for l, v in ref.items()})
    for k, rep in enumerate(reps):
        label = f'{sysname} rep{k+1}'
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*')
               for s in ('PROA','PROB','PROC','PROD')}
        for fi, ts in enumerate(u.trajectory):
            t = 0.1 + DT * fi
            if t > TMAX + 1e-6: break
            for a, b, l in IF:
                pr = capped_distance(sel[a].positions, sel[b].positions, 4.5,
                                     box=ts.dimensions, return_distances=False)
                s = {(int(sel[a].resids[x]), int(sel[b].resids[y])) for x, y in pr}
                rows.append((label, l, t, len(s & ref[l]) / max(len(ref[l]), 1)))
        print(' ', label, 'done', flush=True)
df = pd.DataFrame(rows, columns=['replica', 'interface', 't_ns', 'frac_start_contacts'])
df.to_csv('korb_interface_retention.csv', index=False)
g = df[df.t_ns > 10].groupby(['interface', 'replica']).frac_start_contacts.mean()
for iface in ('DS1 B-C', 'DS2 A-B', 'DS2 C-D'):
    v = g.loc[iface]; print(f'{iface}: {v.min():.3f} to {v.max():.3f}')
print('DS2 overall: %.3f to %.3f' % (min(g.loc['DS2 A-B'].min(), g.loc['DS2 C-D'].min()),
                                     max(g.loc['DS2 A-B'].max(), g.loc['DS2 C-D'].max())))
