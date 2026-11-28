import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, pandas as pd
warnings.filterwarnings('ignore')
D=KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"

def geom(ca, end_lo, end_hi, prev_lo, prev_hi, dbd_lo, dbd_hi, resids):
    idx = {r: i for i, r in enumerate(resids)}
    e = ca[[idx[r] for r in range(end_lo, end_hi+1)]].mean(0)
    p = ca[[idx[r] for r in range(prev_lo, prev_hi+1)]].mean(0)
    d = ca[[idx[r] for r in range(dbd_lo, dbd_hi+1)]].mean(0)
    u = e - p; u /= np.linalg.norm(u)
    v = d - e; L = np.linalg.norm(v); v /= L
    return float(np.degrees(np.arccos(np.clip(u @ v, -1, 1)))), float(L)

# H-NS reference
P, resids = [], []
for l in open('figp/hns_protomer.pdb'):
    if l.startswith('ATOM') and l[12:16].strip() == 'CA':
        resids.append(int(l[22:26])); P.append([float(l[30+8*i:38+8*i]) for i in range(3)])
a_h, d_h = geom(np.array(P), 79, 83, 74, 78, 91, 137, resids)
print('H-NS AlphaFold: angle %.1f deg, end-to-DBD distance %.1f A' % (a_h, d_h))

rows = []
for arch, psf, reps in (('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
                        ('alternating-face','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])):
    for rep in reps:
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and name CA') for s in ('PROA','PROB','PROC','PROD')}
        rr = list(sel['PROA'].resids)
        for i, ts in enumerate(u.trajectory):
            t = 0.1 + 0.5*i
            if t <= 10 or t > 160 or i % 10: continue
            for s in sel:
                a, dd = geom(sel[s].positions, 44, 48, 39, 43, 61, 89, rr)
                rows.append({'arch': arch, 'rep': rep, 'seg': s, 't': t, 'angle': a, 'dist': dd})
df = pd.DataFrame(rows)
df['score'] = np.hypot((df.angle - a_h)/20.0, (df.dist - d_h)/5.0)
print('\nKorB over %d sampled frames: angle %.0f to %.0f deg (median %.0f), distance %.1f to %.1f A (median %.1f)'
      % (len(df), df.angle.min(), df.angle.max(), df.angle.median(),
         df.dist.min(), df.dist.max(), df.dist.median()))
print('\nclosest 6 frames to the H-NS geometry:')
print(df.nsmallest(6, 'score')[['arch','rep','seg','t','angle','dist','score']].round(1).to_string(index=False))
print('\nper-protomer medians:')
print(df.groupby(['arch','seg'])[['angle','dist']].median().round(1).to_string())
eq = []
for arch, psf, pdb in (('same-face','cis_nowat.psf','cis_eq.pdb'), ('alternating-face','straddle_nowat.psf','str_eq.pdb')):
    uu = mda.Universe(f'{D}/{psf}', f'{D}/{pdb}')
    for s in ('PROA','PROB','PROC','PROD'):
        g = uu.select_atoms(f'segid {s} and name CA')
        a, dd = geom(g.positions, 44, 48, 39, 43, 61, 89, list(g.resids))
        eq.append((arch, s, a, dd))
print('\nequilibration-end protomers (the current figure uses same-face PROC):')
for arch, s, a, dd in eq: print('  %-17s %s angle %5.1f  dist %5.1f' % (arch, s, a, dd))
df.to_csv('korb_dbd_orientation.csv', index=False)
