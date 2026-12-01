"""Could an unrestrained 40 bp dimer have supplied the MD donor instead?

Scores every model of the unrestrained 2 KorB + 2 KorA + 40 bp ensemble on the
criteria the restrained trw40 donor had to meet (both hooks clean, no clash
anywhere, oligomerisation helix not already buckled at O20-N24 / O21-N25, KorA
dimer engaged) and prints the same metrics for trw40 model 50, the model that
became the simulated system. Writes fl40_donor_metrics.csv.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import hook_geom as HG
from hook_detail import hook_detail

FL='ens/korab_dimer_fl40_unrest/predictions/result'
T40='ens/korab_dimer_trw40_195/predictions/result'
def donor_metrics(path):
    o=HG.analyse(path)
    ch,ri,rn,an,xyz,bf=HG.load(path)
    korb=[c for c in dict.fromkeys(ch) if not np.isin(rn[ch==c],HG.NUC).any() and ri[ch==c].max()==89]
    buck=[]
    for c in korb:
        for i,j in ((20,24),(21,25)):
            p1=xyz[(ch==c)&(ri==i)&(an=='O')]; p2=xyz[(ch==c)&(ri==j)&(an=='N')]
            if len(p1) and len(p2): buck.append(float(np.linalg.norm(p1[0]-p2[0])))
    hd=hook_detail(path)
    return dict(hooks_clean=o['hooks_clean'], hook_clash=o['hook_clash_2p2'], other_clash=o['other_clash_2p0'],
                dimer_major=o['dimer_major'], buckle_max=round(max(buck),2) if buck else np.nan,
                ins66=sum(1 for r_ in hd if r_.get('d66',99)<4.0), ins68=sum(1 for r_ in hd if r_.get('d68',99)<4.0),
                min_d66=round(min(r_.get('d66',99) for r_ in hd),2))
rows=[]
for tag,folder in (('fl40_unrestrained',FL),):
    for p in sorted(glob.glob(folder+'/result_model_*.pdb')):
        r=donor_metrics(p); r.update(arm=tag, model=int(re.search(r'model_(\d+)',p).group(1))); rows.append(r)
FLd=pd.DataFrame(rows)
m50=donor_metrics(T40+'/result_model_50.pdb'); m50.update(arm='trw40_model50_MD_DONOR', model=50)
print('MD DONOR (trw40 model 50, restrained):')
print('  ', {k:v for k,v in m50.items() if k not in ('arm','model')})
FLd['kora_sum']=FLd.dimer_major.fillna('').apply(lambda s: sum(int(v) for p_ in s.split(';') if p_ for v in p_.split('/')))
print('\nfl40 unrestrained, n=%d:'%len(FLd))
print('  both hooks clean: %d | Arg66 inserted in >=1 chain: %d | zero clashes anywhere: %d | unbuckled: %d'%(
    (FLd.hooks_clean==2).sum(), (FLd.ins66>=1).sum(), ((FLd.hook_clash==0)&(FLd.other_clash==0)).sum(), (FLd.buckle_max<3.5).sum()))
print('  buckle_max median %.2f | min_d66 median %.2f | kora_sum median %.0f'%(
    FLd.buckle_max.median(), FLd.min_d66.median(), FLd.kora_sum.median()))
FLd.to_csv('fl40_donor_metrics.csv',index=False)
