"""Radius of curvature of the 20 bp kor box over the KorA dimer trajectories.

Base-pair centres from the paired C1' atoms of the two strands, antiparallel
pairing i to L+1-i, checked by the median C1'-C1' distance (10.5 A in intact
B-DNA). The radius itself is `curv_compare.median_radius`, the same smoothed
20 bp span used for the predicted models, which is what makes the two
comparable. Writes curv_md.csv, one row per frame per replica.
"""
import os as _os, sys as _sys
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                                 "..", "..", "prediction", "screening"))

import sys, numpy as np, pandas as pd
from curv_compare import median_radius
import MDAnalysis as mda, warnings
warnings.filterwarnings('ignore')
B=KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov"
rows=[]
for rep in (1,2,3):
    u=mda.Universe(f"{B}/kora_rep{rep}_nowat.psf", f"{B}/kora_rep{rep}_prod.dcd")
    A=u.select_atoms("segid DNAA and name C1'")
    Bs=u.select_atoms("segid DNAB and name C1'")
    L=len(A.residues)
    assert len(Bs.residues)==L, (len(Bs.residues), L)
    for ts in u.trajectory:
        pa=A.positions; pb=Bs.positions[::-1]          # antiparallel pairing i <-> L+1-i
        d=np.linalg.norm(pa-pb,axis=1)
        C=0.5*(pa+pb)
        rows.append(dict(rep=rep, frame=ts.frame, R=median_radius(C), c1c1_med=float(np.median(d))))
df=pd.DataFrame(rows)
df.to_csv('curv_md.csv',index=False)
print('C1-C1 median across all frames: %.2f A (WC pairing check)' % df.c1c1_med.median())
for rep,g in df.groupby('rep'):
    print('rep%d  n=%3d frames  R median %6.0f A  q10 %6.0f  q90 %6.0f' % (rep, len(g), g.R.median(), g.R.quantile(.1), g.R.quantile(.9)))
print('ALL   R median %.0f A  q10 %.0f  q90 %.0f' % (df.R.median(), df.R.quantile(.1), df.R.quantile(.9)))
