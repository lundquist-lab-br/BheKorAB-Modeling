import MDAnalysis as mda, numpy as np, warnings, os, sys
warnings.filterwarnings('ignore')
from scipy.spatial import cKDTree
import itertools
SH = np.array(list(itertools.product((-1,0,1),repeat=3)), dtype=float)

def rewrap(psf, dcd, out, anchor_sel, report):
    u = mda.Universe(psf, dcd)
    solute = u.select_atoms('protein or nucleic')
    frags = [u.select_atoms(f'segid {s}') for s in sorted(set(solute.segids))]
    anchor = u.select_atoms(anchor_sel)
    assert anchor.n_atoms > 0
    others = [f for f in frags if not np.array_equal(np.sort(f.indices), np.sort(anchor.indices))]
    ions = u.select_atoms('not (protein or nucleic)')
    W = mda.Writer(out, u.atoms.n_atoms)
    stats = []
    for ts in u.trajectory:
        L = ts.dimensions[:3].astype(float)
        u.atoms.unwrap(compound='fragments', inplace=True)      # each chain whole
        # place anchor (DNA duplex) around the origin, then every other chain in the image closest to it
        anchor.positions = anchor.positions - np.round((anchor.center_of_geometry())/L)*L
        placed = anchor.positions.copy()
        for f in others:
            tree = cKDTree(placed)
            best = None
            for s in SH*L:
                d = tree.query(f.positions[::4] + s, k=1)[0].min()
                if best is None or d < best[0]: best = (d, s)
            f.positions = f.positions + best[1]
            placed = np.vstack([placed, f.positions])
        com = solute.center_of_geometry()
        u.atoms.positions = u.atoms.positions - com                        # solute centred
        ions.positions = ions.positions - np.round(ions.positions/L)*L     # ions into the central box
        W.write(u.atoms)
        # diagnostics
        gaps = []
        for f in frags:
            ca = f.select_atoms('name CA') if f.select_atoms('name CA').n_atoms else f.select_atoms("name P")
            if ca.n_atoms > 1: gaps.append(np.linalg.norm(np.diff(ca.positions, axis=0), axis=1).max())
        cog = np.array([f.center_of_geometry() for f in frags])
        stats.append((max(gaps), cKDTree(cog).query(cog, k=2)[0][:,1].max()))
    W.close()
    st = np.array(stats)
    print(f"{report:26s} frames={len(st):4d}  max intra-chain gap={st[:,0].max():6.2f} A   max nearest-chain COG dist={st[:,1].max():6.1f} A")
    return st

T = [('cis_nowat.psf','cis_eq.dcd','segid DNAA'), ('cis_nowat.psf','cis_rep1.dcd','segid DNAA'), ('cis_nowat.psf','cis_rep2.dcd','segid DNAA'),
     ('straddle_nowat.psf','str_eq.dcd','segid DNAA'), ('straddle_nowat.psf','str_rep1.dcd','segid DNAA'), ('straddle_nowat.psf','str_rep2.dcd','segid DNAA')]
os.makedirs('strided_17nov', exist_ok=True)
for psf, dcd, anc in T:
    rewrap(f'raw17/{psf}', f'raw17/{dcd}', f'strided_17nov/{dcd}', anc, dcd)
for f in os.listdir('raw17'):
    if f.startswith('ds1_'):
        if f.endswith('.dcd'):
            psf = 'raw17/' + ('ds1_kcl50_mg10_r1_prod.pdb' if 'mg10' in f else 'ds1_kcl50_r1_prod.pdb')
            rewrap(psf, f'raw17/{f}', f'strided_17nov/{f}', 'segid PROA', f)
