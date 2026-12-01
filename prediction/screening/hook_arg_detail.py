"""Arg66 against Arg68 across every current arm, one row per KorB chain.

Applies `hook_detail` to all six ensembles and writes hook_arg_detail.csv, then
prints the per-arm percentage of chains with Arg66 inserted, with Arg68
inserted, and with both. This is the table behind the project's standing
finding that it is Arg68 that enters the groove.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from hook_detail import hook_detail

ARMS=[('tet42','ens/korab_tet42_60bp_hexrest',4),
      ('hex_v2_c1','ens/korab_hex_v2_80bp_s10_c1',6),
      ('hex_v2_c2','ens/korab_hex_v2_80bp_s10_c2',6),
      ('hex_v1_b1','ens/korab_hex_alt100_b1',6),
      ('hex_v1_b2','ens/korab_hex_alt100_b2',6),
      ('tet_strfree','ens/korab_tet_strfree60_s20',4)]
def mdir(f):
    return f if glob.glob(os.path.join(f,'result_model_*.pdb')) else os.path.join(f,'predictions','result')
allrows=[]
for arm,folder,nb in ARMS:
    ps=sorted(glob.glob(os.path.join(mdir(folder),'result_model_*.pdb')))
    for p in ps:
        m=int(re.search(r'model_(\d+)',os.path.basename(p)).group(1))
        for r_ in hook_detail(p):
            r_.update(arm=arm, model=m, n_korb=nb); allrows.append(r_)
H=pd.DataFrame(allrows)
H['ins66']=H.d66<4.0; H['ins68']=H.d68<4.0; H['both']=H.ins66&H.ins68
H.to_csv('hook_arg_detail.csv',index=False)
g=H.groupby('arm').agg(chains=('chain','size'), pct_Arg66=('ins66','mean'), pct_Arg68=('ins68','mean'),
                       pct_both=('both','mean'), med_d66=('d66','median'), med_d68=('d68','median'))
g[['pct_Arg66','pct_Arg68','pct_both']]*=100
print(g.round(1).to_string())
