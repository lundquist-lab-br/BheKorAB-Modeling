"""Per-chain AT-hook geometry: which arginine inserts, how deep, and into what.

For every KorB chain of a model, the distance from the Arg66 and Arg68
guanidinium nitrogens to the nearest minor-groove acceptor, the number of
acceptors within 4 A, the base pair each one is nearest, and the hook's contacts
to major-groove base edges. Insertion is read as a guanidinium nitrogen within
4.0 A of an acceptor, the project's criterion; the major-groove count is what
separates a groove-inserted hook from one lying across the backbone.

Imported by `hook_arg_detail.py` and `fl40_donor_metrics.py`. The acceptor and
major-groove atom sets come from `hook_geom.py`, so the two agree by
construction.
"""
import os,sys,glob,re
sys.path.append(os.getcwd())
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import hook_geom as HG

GUAN={'NE','NH1','NH2'}
def hook_detail(path):
    ch,ri,rn,an,xyz,bf = HG.load(path)
    isd=np.isin(rn,HG.NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    dna=[c for c in chains if isd[ch==c].all()]
    dmask=np.isin(ch,dna)
    accm=dmask & np.array([(r,a) in HG.MINOR_ACC for r,a in zip(rn,an)])
    majm=dmask & np.array([(r,a) in HG.MAJOR for r,a in zip(rn,an)])
    tacc=cKDTree(xyz[accm]); tmaj=cKDTree(xyz[majm])
    accres=ri[accm]; accch=ch[accm]
    out=[]
    for c in korb:
        row={'chain':c}
        for r_ in (66,68):
            sel=(ch==c)&(ri==r_)&np.isin(an,list(GUAN))
            g=xyz[sel]
            if len(g)==0: row['d%d'%r_]=np.nan; row['n%d'%r_]=0; continue
            dd,ii=tacc.query(g)
            row['d%d'%r_]=round(float(dd.min()),2)
            row['n%d'%r_]=int(sum(len(x) for x in tacc.query_ball_point(g,4.0)))
            row['bp%d'%r_]=int(accres[ii[int(np.argmin(dd))]])
        hs=(ch==c)&np.isin(ri,HG.HOOK)
        row['major_contacts']=int(sum(len(x) for x in tmaj.query_ball_point(xyz[hs],4.5)))
        row['minor_contacts_all']=int(sum(len(x) for x in tacc.query_ball_point(xyz[hs],4.0)))
        out.append(row)
    return out
