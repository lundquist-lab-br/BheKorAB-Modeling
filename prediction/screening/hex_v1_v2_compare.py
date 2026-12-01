"""Hexamer v1 against v2: hook spacing along the duplex and DNA curvature.

For each model, the base-pair separation between the Arg66/68 footprints of
protomers adjacent along the rod, pooled per generation, with a Mann-Whitney
test and the fraction falling in the 9-11 bp window measured in the same-face
tetramer MD. Then the same comparison for the radius of curvature over 20 bp.
Writes hex_v1_v2_compare.csv.

Expects `V1` and `V2` (the per-generation screen tables with their R20 column,
built by `hex_v1_v2_summary.py`) and the `mdir` helper in the namespace.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import hook_geom as HG
import model_curv as MCv
GUAN = {"NE", "NH1", "NH2"}

from scipy.stats import mannwhitneyu
def spacing(path):
    """bp separation between Arg66/68 guanidinium footprints of protomers adjacent along the rod."""
    ch,ri,rn,an,xyz,bf = HG.load(path)
    isd=np.isin(rn,HG.NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    C=MCv.bp_centres(path)
    if C is None: return []
    foot={}
    for c in korb:
        g=xyz[(ch==c)&np.isin(ri,[66,68])&np.isin(an,list(GUAN))]
        if len(g): foot[c]=int(np.argmin(np.linalg.norm(C-g.mean(0),axis=1)))
    o=HG.analyse(path); path_s=o.get('chain_path','')
    seq=path_s.split('-') if path_s else []
    return [abs(foot[a]-foot[b]) for a,b in zip(seq,seq[1:]) if a in foot and b in foot]

sp={}
for arm,folder in (('v1','ens/korab_hex_alt100_b1'),('v1b','ens/korab_hex_alt100_b2'),
                   ('v2','ens/korab_hex_v2_80bp_s10_c1'),('v2b','ens/korab_hex_v2_80bp_s10_c2')):
    vals=[]
    for p in sorted(glob.glob(os.path.join(mdir(folder),'result_model_*.pdb'))):
        vals+=spacing(p)
    sp.setdefault('v1' if arm.startswith('v1') else 'v2',[]).extend(vals)
a,b=np.array(sp['v1']),np.array(sp['v2'])
print('adjacent-protomer footprint spacing (bp): v1 median %.0f (n=%d), v2 median %.0f (n=%d), p=%.2e'%(
    np.median(a),len(a),np.median(b),len(b),mannwhitneyu(a,b).pvalue))
print('  within 5 bp (same/adjacent groove): v1 %.0f%%, v2 %.0f%%'%(100*(a<=5).mean(),100*(b<=5).mean()))
print('  9-11 bp (the cis MD benchmark): v1 %.0f%%, v2 %.0f%%'%(100*((a>=9)&(a<=11)).mean(),100*((b>=9)&(b<=11)).mean()))
r1=V1.R20.dropna(); r2=V2.R20.dropna()
print('\nradius of curvature over 20 bp: v1 %.0f A (q10 %.0f, q90 %.0f), v2 %.0f A (q10 %.0f, q90 %.0f), p=%.2e'%(
    r1.median(),r1.quantile(.1),r1.quantile(.9),r2.median(),r2.quantile(.1),r2.quantile(.9),
    mannwhitneyu(r1,r2).pvalue))
print('  MD reference: KorB tetramer cis 71 A, straddle 59 A; KorA dimer alone 113 A')
pd.concat([V1.assign(gen='v1'),V2.assign(gen='v2')]).to_csv('hex_v1_v2_compare.csv',index=False)
