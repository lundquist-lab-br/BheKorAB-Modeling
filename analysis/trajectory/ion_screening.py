"""Radial K+ and Cl- concentration profile around the DNA, and the fraction of
phosphate charge neutralised within a given shell. Co-ion exclusion at contact
is the diagnostic that a real counterion atmosphere has formed.
Writes korb_ion_screening_profile.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np
import MDAnalysis as mda
import os
import pandas as pd
from MDAnalysis.lib.distances import distance_array

D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_16nov"

runs = {
    "cis_rep1": ("cis_nowat.psf", "cis_rep1.dcd"),
    "str_rep1": ("straddle_nowat.psf", "str_rep1.dcd")
}

edges = np.arange(0, 25.5, 0.5)
mid = 0.5 * (edges[1:] + edges[:-1])

res = {}
for k, (p, d) in runs.items():
    u = mda.Universe(os.path.join(D, p), os.path.join(D, d))
    dna = u.select_atoms("segid DNAA DNAB")
    dnah = dna[[not n.startswith("H") for n in dna.names]]
    pot = u.select_atoms("segid ION and resname POT")
    cla = u.select_atoms("segid ION and resname CLA")
    prot_pos = u.select_atoms("protein and ((resname LYS and name NZ) or (resname ARG and name CZ) or (resname HSP and name CE1))")
    prot_neg = u.select_atoms("protein and ((resname ASP and name CG) or (resname GLU and name CD))")
    start = int(10 / 0.5)
    cK = np.zeros(len(mid))
    cC = np.zeros(len(mid))
    cP = np.zeros(len(mid))
    cN = np.zeros(len(mid))
    n = 0
    for j, ts in enumerate(u.trajectory):
        if j < start:
            continue
        box = ts.dimensions
        for ag, acc in ((pot, cK), (cla, cC), (prot_pos, cP), (prot_neg, cN)):
            if ag.n_atoms == 0:
                continue
            dm = distance_array(ag.positions, dnah.positions, box=box).min(axis=1)
            acc += np.histogram(dm, bins=edges)[0]
        n += 1
    res[k] = dict(K=np.cumsum(cK / n), Cl=np.cumsum(cC / n), P=np.cumsum(cP / n), N=np.cumsum(cN / n),
                  nframes=n, dna_charge=float(dna.charges.sum()))

rows = []
for k, r in res.items():
    for i, rad in enumerate(mid):
        rows.append(dict(system=k, r=rad, K=r["K"][i], Cl=r["Cl"][i],
                         prot_pos=r["P"][i], prot_neg=r["N"][i],
                         pct_ions=100 * (r["K"][i] - r["Cl"][i]) / 78,
                         pct_total=100 * (r["K"][i] - r["Cl"][i] + r["P"][i] - r["N"][i]) / 78))
pd.DataFrame(rows).to_csv("korb_ion_screening_profile.csv", index=False)