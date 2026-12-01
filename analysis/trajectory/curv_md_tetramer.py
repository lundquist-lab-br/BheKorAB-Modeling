"""Radius of curvature of the 40 bp duplex over the six tetramer replicas.

The same measure as `curv_md_kora.py`, applied to the same-face and
alternating-face tetramer trajectories, three replicas each. Writes
curv_md_tetramer.csv with an `arch` column, which is the simulation reference
the predicted hexamer and tetramer curvatures are judged against.
"""
import os as _os, sys as _sys
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                                 "..", "..", "prediction", "screening"))

import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from curv_compare import median_radius
import MDAnalysis as mda
B=KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
PSF={'cis':'cis_nowat.psf','str':'straddle_nowat.psf'}
rows=[]
for arch in ('cis','str'):
    for rep in (1,2,3):
        u=mda.Universe(f"{B}/{PSF[arch]}", f"{B}/{arch}_rep{rep}.dcd")
        A=u.select_atoms("segid DNAA and name C1'"); Bs=u.select_atoms("segid DNAB and name C1'")
        for ts in u.trajectory:
            pa=A.positions; pb=Bs.positions[::-1]
            rows.append(dict(arch=arch, rep=rep, frame=ts.frame,
                             R=median_radius(0.5*(pa+pb)),
                             c1c1=float(np.median(np.linalg.norm(pa-pb,axis=1)))))
df=pd.DataFrame(rows); df.to_csv('curv_md_tetramer.csv',index=False)
print('C1-C1 median %.2f A  (pairing check)' % df.c1c1.median())
for (a,r),g in df.groupby(['arch','rep']):
    print('%-4s rep%d  n=%3d  R median %6.0f  q10 %6.0f  q90 %6.0f' % (a,r,len(g),g.R.median(),g.R.quantile(.1),g.R.quantile(.9)))
for a,g in df.groupby('arch'):
    print('%-4s ALL   n=%3d  R median %6.0f  q10 %6.0f  q90 %6.0f' % (a,len(g),g.R.median(),g.R.quantile(.1),g.R.quantile(.9)))
