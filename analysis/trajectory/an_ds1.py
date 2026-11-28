import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import sys, os, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import MDAnalysis as mda, numpy as np, pandas as pd
from MDAnalysis.lib.distances import capped_distance
from times import ds1_times
warnings.filterwarnings('ignore')

HOST = KORAB_DATA + "/BheKorB_DS1_dimer_noDNA/strided_23nov"
NEW  = os.path.abspath('ds1new')
TMAX = 140.0

RUNS = {
 'v3 KCl rep1':    (HOST, 'ds1_v3_kcl50_nowat.psf',    'ds1_v3_kcl50_r1_prod.dcd'),
 'v4 KCl rep1':    (NEW,  'ds1_v4_kcl50_r1_nowat.psf', 'ds1_v4_kcl50_r1_prod.dcd'),
 'v4 KCl rep2':    (HOST, 'ds1_v4_kcl50_nowat.psf',    'ds1_v4_kcl50_r2_prod.dcd'),
 'v4 KCl rep3':    (HOST, 'ds1_v4_kcl50_nowat.psf',    'ds1_v4_kcl50_r3_prod.dcd'),
 'v3 KCl+Mg rep1': (HOST, 'ds1_v3_mg10_nowat.psf',     'ds1_v3_mg10_r1_prod.dcd'),
 'v4 KCl+Mg rep1': (NEW,  'ds1_v4_mg10_r1_nowat.psf',  'ds1_v4_mg10_r1_prod.dcd'),
 'v4 KCl+Mg rep2': (HOST, 'ds1_v4_mg10_nowat.psf',     'ds1_v4_mg10_r2_prod.dcd'),
 'v4 KCl+Mg rep3': (HOST, 'ds1_v4_mg10_nowat.psf',     'ds1_v4_mg10_r3_prod.dcd'),
}
PROT = ['PROA', 'PROB']; RES = list(range(16, 25)); NRES = 89
unit = lambda v: v / np.linalg.norm(v)
rng = np.random.default_rng(0)

bend_rows = []; ion_rows = []; conc_rows = []; hb = {}
for run, (D, psf, dcd) in RUNS.items():
    tfull = ds1_times(run); keep = tfull <= TMAX + 1e-4; tt = tfull[keep]; nfr = len(tt)
    u = mda.Universe(f'{D}/{psf}', f'{D}/{dcd}')
    assert len(u.trajectory) == len(tfull), (run, len(u.trajectory), len(tfull))
    sg = lambda p, a, b: u.select_atoms(f'segid {p} and name CA and resid {a}:{b}')
    hx = {p: [sg(p, 5, 9), sg(p, 13, 17), sg(p, 26, 30), sg(p, 34, 38)] for p in PROT}
    oN = {p: (u.select_atoms(f'segid {p} and name O and resid {RES[0]}:{RES[-1]}'),
              u.select_atoms(f'segid {p} and name N and resid {RES[0]+4}:{RES[-1]+4}')) for p in PROT}
    prot = u.select_atoms('protein and not name H*')
    pseg = np.array([0 if s == 'PROA' else 1 for s in prot.segids]); prid = prot.resids
    ions = {n: u.select_atoms(f'resname {n}') for n in ('MG', 'POT', 'CLA')}
    ions = {k: v for k, v in ions.items() if len(v)}
    H = np.zeros((nfr, 2, len(RES)))
    occ = {(n, cut): np.zeros((2, NRES + 1)) for n in ions for cut in (5.0, 6.0)}
    nshell = {n: [] for n in ions}; vols = []; boxv = []; nafter = 0
    nbulk = {n: len(v) for n, v in ions.items()}
    i = 0
    for fi, ts in enumerate(u.trajectory):
        if not keep[fi]: continue
        t = tfull[fi]; box = ts.dimensions
        for j, p in enumerate(PROT):
            cc = [x.positions.mean(0) for x in hx[p]]
            bend_rows.append((run, t, p[-1], np.degrees(np.arccos(np.clip(
                np.dot(unit(cc[1]-cc[0]), unit(cc[3]-cc[2])), -1, 1)))))
            o, nn = oN[p]; H[i, j] = np.linalg.norm(o.positions - nn.positions, axis=1)
        i += 1
        if t <= 10: continue
        nafter += 1; boxv.append(float(np.prod(box[:3])))
        for n, g in ions.items():
            for cut in (5.0, 6.0):
                pr = capped_distance(g.positions, prot.positions, cut, box=box, return_distances=False)
                if len(pr):
                    key = pseg[pr[:, 1]] * 1000 + prid[pr[:, 1]]
                    for k in np.unique(key):
                        occ[(n, cut)][k // 1000, k % 1000] += 1
                    if cut == 5.0: nshell[n].append(len(np.unique(pr[:, 0])))
                elif cut == 5.0: nshell[n].append(0)
        if nafter % 40 == 1:
            pts = rng.random((60000, 3)) * box[:3]
            d = capped_distance(pts, prot.positions, 5.0, box=box, return_distances=False)
            vols.append(len(np.unique(d[:, 0])) / 60000 * float(np.prod(box[:3])))
    assert i == nfr
    hb[run] = H
    for (n, cut), v in occ.items():
        for j, p in enumerate('AB'):
            for r in range(1, NRES + 1):
                ion_rows.append((run, p, n, cut, r, round(float(v[j, r] / max(nafter, 1)), 4)))
    V = float(np.mean(vols)); bv = float(np.mean(boxv))
    for n in ions:
        ns = float(np.mean(nshell[n]))
        conc_rows.append((run, n, nbulk[n], round(ns, 2), round(V, 1), round(bv, 1),
                          round(ns / (V * 6.022e-4), 4), round(nbulk[n] / (bv * 6.022e-4), 4)))
    print(run, 'frames', nfr, 'ns', round(tt[-1], 1), 'after10ns', nafter,
          'ions', {k: len(v) for k, v in ions.items()}, flush=True)

pd.DataFrame(bend_rows, columns=['run', 't_ns', 'protomer', 'bend_deg']).to_csv('korb_ds1_bend_timeseries.csv', index=False)
pd.DataFrame(ion_rows, columns=['run', 'protomer', 'ion', 'cutoff_A', 'resid', 'occupancy']).to_csv('korb_ds1_ion_occupancy.csv', index=False)
pd.DataFrame(conc_rows, columns=['run', 'ion', 'n_total', 'mean_n_in_shell', 'shell_volume_A3',
                                 'box_volume_A3', 'shell_conc_M', 'bulk_conc_M']).to_csv('korb_ds1_ion_concentration.csv', index=False)
np.savez_compressed('ds1_hbond21.npz', res=np.array(RES), **{f'h|{k}': v for k, v in hb.items()})
print('DONE')
