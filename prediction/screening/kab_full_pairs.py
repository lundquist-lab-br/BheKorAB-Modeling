"""KorA-to-KorB residue pairs pooled over the full-length tetramer and hexamer arms.

Counts, for each (KorA residue, KorB residue) pair, the fraction of models in
which they come within 4.5 A, restricted to KorB 49-89 so the numbers compare
with the DBD-only reference ensembles of `kab_interface.py`. Writes
kab_full_pairs.csv.

Pairs are counted once per model, not once per atom pair, so `frac` is the
fraction of models showing the contact.
"""
import os, sys; sys.path.append(os.getcwd())
import glob, re
from collections import Counter
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from kab_interface import load
NUC=['DA','DG','DT','DC']
rows=[]
for arm,d in [('tet_strfree','ens/korab_tet_strfree60_s20'),
              ('hex','ens/korab_hex_alt100_b1'),('hex','ens/korab_hex_alt100_b2')]:
    agg=Counter(); nmod=0
    for p in sorted(glob.glob(os.path.join(d,'result_model_*.pdb'))):
        ch,ri,rn,an,xyz,bf = load(p)
        isd=np.isin(rn,NUC); chains=list(dict.fromkeys(ch))
        korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
        kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
        seen=set()
        for b in korb:
            tb=cKDTree(xyz[ch==b]); rb=ri[ch==b]
            for a in kora:
                ta=cKDTree(xyz[ch==a]); ra=ri[ch==a]
                for k,js in enumerate(tb.query_ball_tree(ta,4.5)):
                    for j in js:
                        if rb[k] >= 49:                      # DBD fragment range only
                            seen.add((int(ra[j]), int(rb[k])))
        for pr in seen: agg[pr]+=1
        nmod+=1
    for (a,b),c in agg.items():
        rows.append(dict(arm=arm, kora_res=a, korb_res=b, n_models=c, nmod=nmod))
df=pd.DataFrame(rows)
df=df.groupby(['arm','kora_res','korb_res'], as_index=False).agg(n_models=('n_models','sum'), nmod=('nmod','sum'))
df['frac']=df.n_models/df.nmod
df.to_csv('kab_full_pairs.csv', index=False)
for arm,g in df.groupby('arm'):
    print('\n%s (DBD-range contacts only)' % arm)
    for _,r in g.sort_values('frac', ascending=False).head(10).iterrows():
        print('    KorA %-3d - KorB %-3d  %5.1f%%' % (r.kora_res, r.korb_res, 100*r.frac))
