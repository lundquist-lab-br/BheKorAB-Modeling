"""Side-by-side table of the two hexamer generations.

Merges the v1 screen (screen_hex_v1.csv, produced by running `screen_dec1.py`
over the two v1 ensembles, which were extracted without their confidence
metrics) with the per-model confidence and ipTM from check_hex_b1.csv and
check_hex_b2.csv, adds the smoothed 20 bp radius for both generations, and
prints topology, duplex integrity, clean-hook count, engaged-dimer fraction,
ipTM and curvature for v1 and v2 on one line each.

Builds the `V1` and `V2` tables that `hex_v1_v2_compare.py` then tests.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import curv_compare as CC
import model_curv as MCv


def mdir(f):
    return f if glob.glob(os.path.join(f, "result_model_*.pdb")) else os.path.join(f, "predictions", "result")

V1=pd.read_csv('screen_hex_v1.csv')
# v1 ensembles were extracted without metrics; confidence/ipTM live in check_hex_b*.csv
chk=[]
for arm,f in (('hex_v1_b1','check_hex_b1.csv'),('hex_v1_b2','check_hex_b2.csv')):
    t=pd.read_csv(f); t['arm']=arm; chk.append(t)
chk=pd.concat(chk)[['arm','model','confidence_score','iptm']]
V1=V1.drop(columns=[c for c in ('confidence_score','iptm') if c in V1],errors='ignore').merge(chk,on=['arm','model'],how='left')
V2=pd.read_csv('screen_dec1.csv'); V2=V2[V2.arm.str.startswith('hex_v2')]
# curvature, smoothed, radius over a 20 bp span
def curv(folder):
    out=[]
    for p in sorted(glob.glob(os.path.join(mdir(folder),'result_model_*.pdb'))):
        C=MCv.bp_centres(p)
        if C is not None and len(C)>=30:
            out.append((int(re.search(r'model_(\d+)',os.path.basename(p)).group(1)), CC.median_radius(C)))
    return pd.DataFrame(out,columns=['model','R20'])
cv={}
for arm,folder in (('hex_v1_b1','ens/korab_hex_alt100_b1'),('hex_v1_b2','ens/korab_hex_alt100_b2'),
                   ('hex_v2_c1','ens/korab_hex_v2_80bp_s10_c1'),('hex_v2_c2','ens/korab_hex_v2_80bp_s10_c2')):
    cv[arm]=curv(folder).assign(arm=arm)
CV=pd.concat(cv.values())
V1=V1.merge(CV,on=['arm','model'],how='left'); V2=V2.merge(CV,on=['arm','model'],how='left')
print('%-34s %4s %7s %7s %9s %6s %9s %9s %8s'%('arm','n','topo%','DNAok%','clean med','all6','dimers%','ipTM','R20 (A)'))
for nm,x in (('v1  100 bp, 11 restraints, no pins',V1),('v2   80 bp, 25 restraints + pins',V2)):
    print('%-34s %4d %6.0f%% %6.0f%% %9.1f %6d %8.0f%% %9.3f %8.0f'%(
        nm,len(x),100*x.topo_ok.mean(),100*x.dna_ok.mean(),x.hooks_clean.median(),
        int((x.hooks_clean==6).sum()),100*x.all_dimers.mean(),x.iptm.median(),x.R20.median()))
