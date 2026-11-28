"""Regenerate the tetramer time series behind Figs. W, X and Y at the final 160 ns window."""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, pandas as pd, warnings
from MDAnalysis.lib.distances import capped_distance
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMAX, DT, NRES = 160.0, 0.5, 89
RES = list(range(16, 25))
IF = [('PROA', 'PROB', 'DS2 A-B'), ('PROB', 'PROC', 'DS1 B-C'), ('PROC', 'PROD', 'DS2 C-D')]
SYS = [('cis', 'cis_nowat.psf', ['cis_rep1', 'cis_rep2', 'cis_rep3']),
       ('straddle', 'straddle_nowat.psf', ['str_rep1', 'str_rep2', 'str_rep3'])]
unit = lambda v: v / np.linalg.norm(v)

bend_rows, ret_rows, hb, tt, pooled = [], [], {}, {}, {}
for sysname, psf, reps in SYS:
    acc = {l: np.zeros((NRES, NRES)) for _, _, l in IF}
    ref = {l: None for _, _, l in IF}
    nacc = 0
    for k, rep in enumerate(reps):
        label = f'{sysname} rep{k+1}'
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*')
               for s in ('PROA', 'PROB', 'PROC', 'PROD')}
        sg = lambda p, a, b: u.select_atoms(f'segid {p} and name CA and resid {a}:{b}')
        hx = {p: [sg(p, 5, 9), sg(p, 13, 17), sg(p, 26, 30), sg(p, 34, 38)]
              for p in ('PROA', 'PROB', 'PROC', 'PROD')}
        oN = {p: (u.select_atoms(f'segid {p} and name O and resid {RES[0]}:{RES[-1]}'),
                  u.select_atoms(f'segid {p} and name N and resid {RES[0]+4}:{RES[-1]+4}'))
              for p in ('PROA', 'PROB', 'PROC', 'PROD')}
        nfr = int(round((TMAX - 0.1) / DT)) + 1
        H = np.zeros((nfr, 4, len(RES))); T = np.zeros(nfr)
        first = {l: None for _, _, l in IF}
        i = 0
        for fi, ts in enumerate(u.trajectory):
            t = 0.1 + DT * fi
            if t > TMAX + 1e-6: break
            T[i] = t
            for pi, p in enumerate('ABCD'):
                seg = 'PRO' + p
                cc = [x.positions.mean(0) for x in hx[seg]]
                bend_rows.append((label, p, t, float(np.degrees(np.arccos(np.clip(
                    np.dot(unit(cc[1]-cc[0]), unit(cc[3]-cc[2])), -1, 1))))))
                o, n = oN[seg]; H[i, pi] = np.linalg.norm(o.positions - n.positions, axis=1)
            for a, b, l in IF:
                pr = capped_distance(sel[a].positions, sel[b].positions, 4.5,
                                     box=ts.dimensions, return_distances=False)
                M = np.zeros((NRES, NRES))
                M[sel[a].resids[pr[:, 0]] - 1, sel[b].resids[pr[:, 1]] - 1] = 1.0
                if first[l] is None:
                    first[l] = M.copy()
                    if ref[l] is None: ref[l] = M.copy()
                nref = first[l].sum()
                ret_rows.append((label, l, t, float((M * first[l]).sum() / max(nref, 1))))
                if t > 10: acc[l] += M; nacc += 1
            i += 1
        hb[label] = H[:i]; tt[label] = T[:i]
        print(label, i, 'frames to', round(T[i-1], 1), 'ns', flush=True)
    for _, _, l in IF:
        pooled[f'{sysname}|{l}'] = acc[l] / (nacc / 3.0)
        pooled[f'ref|{sysname}|{l}'] = ref[l] > 0

pd.DataFrame(bend_rows, columns=['replica', 'protomer', 't_ns', 'bend_deg']).to_csv(
    'korb_buckle_timeseries.csv', index=False)
pd.DataFrame(ret_rows, columns=['replica', 'interface', 't_ns', 'retention']).to_csv(
    'korb_interface_retention.csv', index=False)
np.savez_compressed('hbond21.npz', res=np.array(RES),
                    **{f'h|{k}': v for k, v in hb.items()}, **{f't|{k}': v for k, v in tt.items()})
np.savez_compressed('pooled21.npz', **pooled)
print('DONE')
