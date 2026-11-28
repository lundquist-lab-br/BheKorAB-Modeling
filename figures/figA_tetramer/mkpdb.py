# -*- coding: utf-8 -*-
"""Write the end-of-equilibration state (still restrained at k=0.1) as a clean PDB."""
import numpy as np, MDAnalysis as mda, warnings
warnings.filterwarnings('ignore')
D='hpc/scp-1e0d1c6836d169a4/'
box=np.array([181.383702628, 90.7015978857, 95.6918426867, 90., 90., 90.])
u=mda.Universe(D+'korb_cis.psf', D+'cis_eq.coor', format='NAMDBIN')
u.dimensions=box
sel=u.select_atoms('protein or nucleic')
print('atoms total %d, solute %d, chains %s' % (len(u.atoms), len(sel), sorted(set(sel.segids))))
sel.unwrap(compound='fragments', inplace=True)          # bonds from the psf
chains=[sel.select_atoms(f'segid {s}') for s in sorted(set(sel.segids))]
big=max(chains, key=len); ref=big.center_of_geometry()
for ch in chains:
    shift=np.round((ch.center_of_geometry()-ref)/box[:3])*box[:3]
    if shift.any():
        ch.positions = ch.positions - shift
        print('  moved %s by %s' % (ch.segids[0], shift))
sel.positions -= sel.center_of_geometry()
print('extent (A): %.1f x %.1f x %.1f' % tuple(np.ptp(sel.positions, axis=0)))
# sanity: no chain should be split
for ch in chains:
    print('  %s: %d atoms, max intra-chain span %.1f A' % (ch.segids[0], len(ch), np.ptp(ch.positions,axis=0).max()))
sel.write('figz/korb_cis_eq_end.pdb')
print('wrote figz/korb_cis_eq_end.pdb')

# chain ids so the file is convenient outside VMD
cmap={'PROA':'A','PROB':'B','PROC':'C','PROD':'D','DNAA':'E','DNAB':'F'}
try:
    sel.universe.add_TopologyAttr('chainIDs')
except Exception:
    pass
for at in sel:
    at.chainID = cmap[at.segid]
sel.write('figz/korb_cis_eq_end.pdb')
print('rewrote with chain ids')
