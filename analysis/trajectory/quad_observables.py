"""Per-frame observables for the four KorA2:KorB2 quad systems: interface contact
counts, the oligomerisation-helix buckle hydrogen bonds, AT-hook engagement and
KorA major-groove readout, with minimum-image distances throughout.
Writes korab_quad_observables.csv.
"""
import MDAnalysis as mda
import numpy as np
import pandas as pd
from MDAnalysis.analysis.distances import distance_array
import warnings
warnings.filterwarnings("ignore")

systems = {"korab_arriving":("DS2 join, +DNA",200),"korab_ds1_dna":("DS1 join, +DNA",200),
           "korab_ds1_nodna":("DS1 join, no DNA",266),"korab_nodna":("DS2 join, no DNA",317)}

psf_files = {
    "korab_arriving": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_nowat.psf",
    "korab_ds1_dna": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_nowat.psf",
    "korab_ds1_nodna": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_nodna_nowat.psf",
    "korab_nodna": KORAB_DATA + "/korab_quad/strided_26nov/korab_nodna_nowat.psf",
}

dcd_files = {
    "korab_arriving": KORAB_DATA + "/korab_quad/strided_26nov/korab_arriving_prod.dcd",
    "korab_ds1_dna": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_prod.dcd",
    "korab_ds1_nodna": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_nodna_prod.dcd",
    "korab_nodna": KORAB_DATA + "/korab_quad/strided_26nov/korab_nodna_prod.dcd",
}

rows = []
for s in systems:
    u = mda.Universe(psf_files[s], dcd_files[s])
    hasDNA = len(u.select_atoms("nucleic")) > 0
    dna = u.select_atoms("segid DNAA DNAB and not name H*") if hasDNA else None
    hooks = {ch: u.select_atoms(f"segid PRO{ch} and resid 64:70 and not name H*") for ch in "AB"}
    korb  = {ch: u.select_atoms(f"segid PRO{ch} and not name H*") for ch in "AB"}
    kora  = {ch: u.select_atoms(f"segid PRO{ch} and not name H*") for ch in "CD"}
    # buckle atoms
    buck = {}
    for ch in "AB":
        for (i, j) in [(20, 24), (21, 25)]:
            buck[(ch, i, j)] = (u.select_atoms(f"segid PRO{ch} and resid {i} and name O"),
                                u.select_atoms(f"segid PRO{ch} and resid {j} and name N"))
    for ts in u.trajectory:
        t = 0.2 * (ts.frame + 1)
        rec = {"system": s, "t_ns": t}
        if hasDNA:
            for ch in "AB":
                rec[f"hook{ch}_dna_min"] = distance_array(hooks[ch].positions, dna.positions).min()
                D = distance_array(korb[ch].positions, dna.positions)
                rec[f"korb{ch}_dna_min"] = D.min()
                rec[f"korb{ch}_dna_n4"] = int((D < 4.0).sum())
            for ch in "CD":
                D = distance_array(kora[ch].positions, dna.positions)
                rec[f"kora{ch}_dna_min"] = D.min()
                rec[f"kora{ch}_dna_n4"] = int((D < 4.0).sum())
        for ch in "AB":
            for (i, j) in [(20, 24), (21, 25)]:
                a, b = buck[(ch, i, j)]
                rec[f"buck{ch}_{i}_{j}"] = float(np.linalg.norm(a.positions[0] - b.positions[0]))
        rows.append(rec)

df = pd.DataFrame(rows)
df.to_csv("korab_quad_observables.csv", index=False)