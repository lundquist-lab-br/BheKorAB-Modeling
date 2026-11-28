import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, collections, pandas as pd
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMIN, TMAX, DT, CUT = 10.0, 160.0, 0.5, 4.5
IFACE = [('PROA','PROB','DS2 A-B'), ('PROB','PROC','DS1 B-C'), ('PROC','PROD','DS2 C-D')]
ARCH = [('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
        ('alternating-face','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])]
rows = []
for arch, psf, reps in ARCH:
    for ri, rep in enumerate(reps, 1):
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*') for s in ('PROA','PROB','PROC','PROD')}
        eq = {lab: collections.Counter() for _,_,lab in IFACE}; neq = 0
        per = {lab: [] for _,_,lab in IFACE}; times = []
        for i, ts in enumerate(u.trajectory):
            t = 0.1 + DT*i
            if t > TMAX + 1e-6: break
            first10 = t <= TMIN
            if first10: neq += 1
            else: times.append(t)
            for a,b,lab in IFACE:
                pr = capped_distance(sel[a].positions, sel[b].positions, CUT,
                                     box=ts.dimensions, return_distances=False)
                pp = {(int(sel[a].resids[x]), int(sel[b].resids[y])) for x,y in pr}
                if first10: eq[lab].update(pp)
                else: per[lab].append(pp)
        for a,b,lab in IFACE:
            ref = {p for p,c in eq[lab].items() if c >= 0.8*neq}
            for t, pp in zip(times, per[lab]):
                rows.append({'arch': arch, 'rep': ri, 'iface': lab, 't': t,
                             'npairs': len(pp),
                             'frac_ref80': len(pp & ref)/len(ref) if ref else np.nan})
        print(arch, rep, 'done', {lab: len({p for p,c in eq[lab].items() if c >= 0.8*neq}) for _,_,lab in IFACE})
df = pd.DataFrame(rows)
df.to_csv('korb_interface_contact_counts.csv', index=False)
s = df.groupby(['iface','arch','rep']).agg(mean_pairs=('npairs','mean'), sd=('npairs','std'),
                                           mean_ref80=('frac_ref80','mean'), min_ref80=('frac_ref80','min'))
print(s.round(3).to_string())
