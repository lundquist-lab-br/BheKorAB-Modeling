"""Per-frame observables for the three KorA dimer + 20 bp replicas: KorA-KorA
interface size, per-protomer DNA contacts and the terminal base pairs.
Writes kora_dimer_dna_observables.csv.
"""
import MDAnalysis as mda
import numpy as np
import pandas as pd
from MDAnalysis.analysis.distances import distance_array

d = "hpc/scp-1e0d1c6836d169a4"

psf_files = {
    1: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    2: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    3: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
}
dcd_files = {
    1: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_prod.dcd",
    2: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep2_prod.dcd",
    3: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep3_prod.dcd",
}

kr = []
occ = {}
for rp in [1, 2, 3]:
    u = mda.Universe(psf_files[rp], dcd_files[rp])
    A = u.select_atoms("segid PROA and not name H*")
    B = u.select_atoms("segid PROB and not name H*")
    dna = u.select_atoms("segid DNAA DNAB and not name H*")
    bases = u.select_atoms("segid DNAA DNAB and not (nucleicbackbone or nucleicsugar) and not name H*")
    sel = {ch: {rr: u.select_atoms(f"segid PRO{ch} and resid {rr} and not name H*") for rr in (52, 63)} for ch in "AB"}
    nres = {}
    for ts in u.trajectory:
        box = ts.dimensions
        t = 0.5 * (ts.frame + 1)
        rec = {"rep": rp, "t_ns": t, "dimer_n4": int((distance_array(A.positions, B.positions, box=box) < 4).sum())}
        for ch, ag in (("A", A), ("B", B)):
            rec[f"dna{ch}_n4"] = int((distance_array(ag.positions, dna.positions, box=box) < 4).sum())
            rec[f"base{ch}_n4"] = int((distance_array(ag.positions, bases.positions, box=box) < 4).sum())
            for rr in (52, 63):
                dmin = distance_array(sel[ch][rr].positions, bases.positions, box=box).min()
                rec[f"{ch}_{rr}_base_min"] = dmin
            Dp = distance_array(ag.positions, dna.positions, box=box).min(axis=1)
            for i in np.where(Dp < 4.5)[0]:
                at = ag[i]
                k = (ch, int(at.resid), at.resname)
                nres[k] = nres.get(k, 0) + 1
        kr.append(rec)
    occ[rp] = (nres, len(u.trajectory))

ka = pd.DataFrame(kr)
ka.to_csv("kora_dimer_dna_observables.csv", index=False)