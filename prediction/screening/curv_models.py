"""Radius of curvature of every model in an ensemble, written to curv_models.csv.

Measures the duplex of each model with the smoothed 20 bp span of
`curv_compare.median_radius`, which is the measure that compares like for like
against the MD trajectories (`analysis/trajectory/curv_md_kora.py` and
`curv_md_tetramer.py` use the same function). Arms are the 60 bp free-terminal
tetramer and the two 100 bp alternating hexamer batches.

`curvature.window_radii` is the earlier, unsmoothed pass, kept because the first
comparison of smoothing windows (k = 1, 3, 5, 9) was made with it.
"""
import sys, numpy as np, pandas as pd, glob, re
sys.path.append('.')
from curv_compare import median_radius
from model_curv import bp_centres
rows=[]
for arm,d in [('tet_strfree 60bp','ens/korab_tet_strfree60_s20'),
              ('hex_b1 100bp','ens/korab_hex_alt100_b1'),
              ('hex_b2 100bp','ens/korab_hex_alt100_b2')]:
    for p in sorted(glob.glob(d+'/result_model_*.pdb')):
        C=bp_centres(p)
        if C is None: continue
        rows.append(dict(src=arm, model=int(re.search(r'model_(\d+)',p).group(1)), R=median_radius(C)))
pd.DataFrame(rows).to_csv('curv_models.csv',index=False)
df=pd.DataFrame(rows)
for s in df.src.unique():
    v=df[df.src==s].R
    print('%-18s n=%3d  R median %6.0f A  q10 %6.0f  q90 %6.0f' % (s, len(v), v.median(), v.quantile(.1), v.quantile(.9)))
