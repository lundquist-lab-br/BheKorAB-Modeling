"""Does the duplex come back on itself?

Model 9 is caught by base pairing (no pair survives). Models 33, 51 and 74 are
intact, fully paired duplexes that nevertheless fold back, so pairing cannot
see them. A folded-back duplex brings base pairs that are DISTANT IN SEQUENCE
close in SPACE. Measured as the minimum centre-to-centre distance between base
pairs separated by more than 20 bp along the chain; a straight or gently curved
duplex keeps those far apart, while a hairpin-like return drops it toward the
~20 A of two stacked helices side by side.
"""
import os, sys
sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd
from model_curv import bp_centres

rows=[]
for arm,d in [('tet_strfree','ens/korab_tet_strfree60_s20'),
              ('hex_b1','ens/korab_hex_alt100_b1'),
              ('hex_b2','ens/korab_hex_alt100_b2')]:
    for p in sorted(glob.glob(os.path.join(d,'result_model_*.pdb'))):
        C=bp_centres(p)
        if C is None or len(C)<30: continue
        n=len(C)
        D=np.linalg.norm(C[:,None,:]-C[None,:,:],axis=2)
        sep=np.abs(np.arange(n)[:,None]-np.arange(n)[None,:])
        far=sep>20
        rows.append(dict(arm=arm, model=int(re.search(r'model_(\d+)',p).group(1)),
                         min_far_approach=float(D[far].min()),
                         end_to_end=float(D[0,-1]), contour=float(np.linalg.norm(np.diff(C,axis=0),axis=1).sum())))
pd.DataFrame(rows).to_csv('selfapproach.csv', index=False)
print('done', len(rows))
