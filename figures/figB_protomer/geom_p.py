# -*- coding: utf-8 -*-
"""Camera, regions and labels for the protomer comparison figure."""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import json, subprocess
import numpy as np, MDAnalysis as mda, warnings
warnings.filterwarnings('ignore')
STRIDE = _os.path.join(KORAB_VMD, "stride_MACOSXARM64")

def chain_pdb(src, sel, out):
    u = mda.Universe(src); ag = u.select_atoms(sel)
    ag.write(out); return out


def ss_elements(pdb):
    out = subprocess.run([STRIDE, pdb], capture_output=True, text=True).stdout
    ss = {int(l[11:15]): l[24] for l in out.split('\n') if l.startswith('ASG')}
    n = max(ss); s = ''.join(ss.get(i, '-') for i in range(1, n+1))
    el, cur, start = [], None, None
    for i, c in enumerate(s, 1):
        k = 'H' if c in 'HI' else ('G' if c == 'G' else ('E' if c in 'EB' else '-'))
        if k != cur:
            if cur in ('H','E','G') and i-start >= (2 if cur=='E' else 3): el.append((cur, start, i-1))
            cur, start = k, i
    if cur in ('H', 'E', 'G') and n-start >= 2: el.append((cur, start, n))
    nh = ne = ng = 0; named = []
    for k, a, b in el:
        if k == 'H': nh += 1; named.append((f'\u03b1{nh}', a, b))
        elif k == 'G': ng += 1; named.append((f'\u03b7{ng}', a, b))
        else: ne += 1; named.append((f'\u03b2{ne}', a, b))
    return named, s

def camera(pdb, axis_resids, up_resids):
    """x along the long helix, y chosen so the `up_resids` centroid lies up."""
    u = mda.Universe(pdb)
    ca = u.select_atoms('name CA')
    ax = u.select_atoms('name CA and resid %d:%d' % axis_resids).positions
    e1 = np.linalg.svd(ax - ax.mean(0))[2][0]
    if np.dot(ax[-1] - ax[0], e1) < 0: e1 = -e1
    up = u.select_atoms('name CA and resid %d:%d' % up_resids).center_of_geometry()
    v = up - ca.center_of_geometry(); v -= e1*np.dot(v, e1)
    e2 = v/np.linalg.norm(v)
    R = np.vstack([e1, e2, np.cross(e1, e2)])
    if np.linalg.det(R) < 0: R[2] = -R[2]
    return R, ca.center_of_geometry(), u

INFO = {}
for tag, pdb, axr, upr in (('korb', 'korb_protomer.pdb', (3, 39), (61, 89)),
                           ('hns',  'hns_protomer.pdb',  (23, 68), (91, 137))):
    named, s = ss_elements(pdb)
    R, C, u = camera(pdb, axr, upr)
    heavy = u.select_atoms('protein and not name H*')
    p = (heavy.positions - C) @ R.T
    INFO[tag] = dict(R=R.tolist(), centre=C.tolist(), ss=[{'name': n, 'first': a, 'last': b} for n, a, b in named],
                     extent=[float(p[:, 0].min()), float(p[:, 0].max()),
                             float(p[:, 1].min()), float(p[:, 1].max())])
    print(tag, 'elements:', ', '.join(f'{n} {a}-{b}' for n, a, b in named))
    print('    extent x %.1f to %.1f, y %.1f to %.1f' % tuple(INFO[tag]['extent']))
json.dump(INFO, open('info.json', 'w'), indent=1)
