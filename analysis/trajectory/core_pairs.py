"""Conserved hydrophobic core pairs of the DS1 and DS2 interfaces: per-frame
CB-CB distances for each pair in both tetramer arms, plus the symmetry of
equivalent pairs across the two-fold.
Writes korb_core_pair_distances.csv and korb_interface_symmetry.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda
import numpy as np
import pandas as pd
import warnings
warnings.simplefilter('ignore')
from MDAnalysis.lib.distances import distance_array

D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
REPS = {
    'cis rep1': ('cis_nowat.psf', 'cis_rep1.dcd'),
    'cis rep2': ('cis_nowat.psf', 'cis_rep2.dcd'),
    'cis rep3': ('cis_nowat.psf', 'cis_rep3.dcd'),
    'straddle rep1': ('straddle_nowat.psf', 'str_rep1.dcd'),
    'straddle rep2': ('straddle_nowat.psf', 'str_rep2.dcd'),
    'straddle rep3': ('straddle_nowat.psf', 'str_rep3.dcd'),
}
IFACE = {
    'DS2 A-B': ('PROA', 'PROB'),
    'DS1 B-C': ('PROB', 'PROC'),
    'DS2 C-D': ('PROC', 'PROD'),
}
PAIRS = {
    'DS1 B-C': [('L6', 'L17', 6, 17), ('M9', 'I13', 9, 13)],
    'DS2 A-B': [('I32', 'I35', 32, 35), ('L46', 'I43', 46, 43), ('V47', 'V47', 47, 47)],
    'DS2 C-D': [('I32', 'I35', 32, 35), ('L46', 'I43', 46, 43), ('V47', 'V47', 47, 47)],
}

rows = []
for rep, (psf, dcd) in REPS.items():
    u = mda.Universe(f'{D}/{psf}', f'{D}/{dcd}')
    res = {}
    for k, (a, b) in IFACE.items():
        for rid in set([x for pr in PAIRS[k] for x in pr[2:]]):
            for seg in (a, b):
                res[(seg, rid)] = u.select_atoms(f'segid {seg} and resid {rid} and not name H*')
    for i, ts in enumerate(u.trajectory):
        box = ts.dimensions
        t = 0.1 + 0.5 * i
        for k, (a, b) in IFACE.items():
            for (n1, n2, r1, r2) in PAIRS[k]:
                d1 = distance_array(res[(a, r1)].positions, res[(b, r2)].positions, box=box).min()
                d2 = distance_array(res[(a, r2)].positions, res[(b, r1)].positions, box=box).min()
                rows.append((rep, k, f'{n1}-{n2}', t, d1, 'fwd'))
                rows.append((rep, k, f'{n1}-{n2}', t, d2, 'rev'))

cp = pd.DataFrame(rows, columns=['replica', 'interface', 'pair', 't_ns', 'min_dist_A', 'sym_copy'])
cp.to_csv('korb_core_pair_distances.csv', index=False)