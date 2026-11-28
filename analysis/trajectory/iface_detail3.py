import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, collections, json
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMIN, TMAX, DT = 10.0, 160.0, 0.5
IFACE = [('PROA','PROB','DS2 A-B'), ('PROB','PROC','DS1 B-C'), ('PROC','PROD','DS2 C-D')]
ARCH = [('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
        ('alternating-face','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])]
unit = lambda v: v/np.linalg.norm(v)

pooled = {}; ang = []; ab_sets = {}
for arch, psf, reps in ARCH:
    cnt = {l: collections.Counter() for _,_,l in IFACE}; n = 0
    for rep in reps:
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*') for s in ('PROA','PROB','PROC','PROD')}
        hx = {s: (u.select_atoms(f'segid {s} and name CA and resid 26:31'),
                  u.select_atoms(f'segid {s} and name CA and resid 42:47')) for s in ('PROA','PROB')}
        early, late = collections.Counter(), collections.Counter()
        ne = nl = 0
        for i, ts in enumerate(u.trajectory):
            t = 0.1 + DT*i
            if t <= TMIN or t > TMAX + 1e-6: continue
            n += 1
            for a,b,l in IFACE:
                pr = capped_distance(sel[a].positions, sel[b].positions, 4.5,
                                     box=ts.dimensions, return_distances=False)
                cnt[l].update({(int(sel[a].resids[x]), int(sel[b].resids[y])) for x,y in pr})
            if arch == 'same-face' and rep == 'cis_rep1':
                pr = capped_distance(sel['PROA'].positions, sel['PROB'].positions, 4.5,
                                     box=ts.dimensions, return_distances=False)
                s_ = {(int(sel['PROA'].resids[x]), int(sel['PROB'].resids[y])) for x,y in pr}
                if t <= 30: early.update(s_); ne += 1
                elif t > 140: late.update(s_); nl += 1
                va = unit(hx['PROA'][1].positions.mean(0) - hx['PROA'][0].positions.mean(0))
                vb = unit(hx['PROB'][1].positions.mean(0) - hx['PROB'][0].positions.mean(0))
                ang.append((t, float(np.degrees(np.arccos(np.clip(np.dot(va, vb), -1, 1))))))
        if arch == 'same-face' and rep == 'cis_rep1':
            ab_sets = {'early': {k for k,v in early.items() if v/ne >= 0.9},
                       'late':  {k for k,v in late.items()  if v/nl >= 0.9}}
    nf = n // len(reps) * len(reps)
    for a,b,l in IFACE:
        core = {k for k,v in cnt[l].items() if v/nf >= 0.90}
        uniq = {tuple(sorted(k)) for k in core}
        both = {k for k in uniq if (k[0],k[1]) in core and (k[1],k[0]) in core and k[0] != k[1]}
        pooled[f'{arch}|{l}'] = dict(pairs=len(core), distinct=len(uniq),
                                     symmetric_couples=len(both), list=sorted(core))
        pooled[f'{arch}|{l}']['counter'] = {f'{k[0]}-{k[1]}': v for k, v in cnt[l].items()}
        pooled[f'{arch}|{l}']['n_pooled_frames'] = nf
        print(f'{arch:17s} {l}: {len(core):3d} ordered pairs above 90% of {nf} pooled frames '
              f'-> {len(uniq):3d} distinct contacts, {len(both)} seen in both orientations')

ang = np.array(ang)
print('\\ncis rep1 A-B helix crossing angle: 10-30 ns %.1f deg, 140-160 ns %.1f deg, overall %.1f to %.1f'
      % (ang[(ang[:,0]<=30),1].mean(), ang[(ang[:,0]>140),1].mean(), ang[:,1].min(), ang[:,1].max()))
e, l = ab_sets['early'], ab_sets['late']
print('A-B cis rep1: %d pairs early, %d late, %d shared' % (len(e), len(l), len(e & l)))
print('  kept  :', sorted(e & l))
print('  lost  :', sorted(e - l))
print('  gained:', sorted(l - e))
json.dump({k: {kk: (vv if kk != 'list' else [list(x) for x in vv]) for kk, vv in v.items()}
           for k, v in pooled.items()} |
          {'ab_cis_rep1': {k: sorted([list(x) for x in v]) for k, v in
                           dict(early=e, late=l, kept=e & l, lost=e - l, gained=l - e).items()},
           'ab_crossing_angle': ang.tolist()},
          open('korb_interface_pairs2.json','w'))
