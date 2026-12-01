"""DS1 against DS2 in the two 2+2 ensembles, as a tier table.

Takes the per-model state calls of `ds_state.py` for the unrestrained 40 bp
ensemble and the restrained trw40 ensemble and reports, at each quality tier
from all models down to clean hooks with an engaged KorA dimer and no hook
clash, how many models join through DS1 and how many through DS2. Writes
ds_state_summary.csv, then lists the top eight strict-DS1 models of each
ensemble by ipTM.
"""
import pandas as pd

u = pd.read_csv('ds_unrestrained40.csv')
t=pd.read_csv('ds_trw40.csv')
rows=[]
def tier_rows(d,label):
    f={'all models':d,
       'interface formed':d[d.interface=='yes'],
       'both hooks inserted':d[(d.interface=='yes')&(d.hooks_inserted==2)],
       'both hooks clean':d[(d.interface=='yes')&(d.hooks_clean==2)],
       'hooks clean + KorA engaged':d[(d.interface=='yes')&(d.hooks_clean==2)&(d.kora_engaged)],
       'hooks clean + KorA + no hook clash':d[(d.interface=='yes')&(d.hooks_clean==2)&(d.kora_engaged)&(d.hook_clash_2p2==0)],
       'top 50 by ipTM':d.nlargest(50,'iptm')}
    for k,v in f.items():
        n1=int((v.state=='DS1').sum()); n2=int((v.state=='DS2').sum())
        rows.append(dict(ensemble=label,tier=k,n=len(v),DS1=n1,DS2=n2,
                         pct_DS1=round(100*n1/(n1+n2),1) if n1+n2 else None))
tier_rows(u,'unrestrained 40 bp (n=500)')
tier_rows(t,'trw40 restrained (n=195)')
summary=pd.DataFrame(rows)
summary.to_csv('ds_state_summary.csv',index=False)
print(summary.to_string(index=False))

import pandas as pd, os, shutil, glob
u=pd.read_csv('ds_unrestrained40.csv'); t=pd.read_csv('ds_trw40.csv')
strict=lambda d:(d.state=='DS1')&(d.hooks_clean==2)&(d.kora_engaged)&(d.hook_clash_2p2==0)
us=u[strict(u)].copy(); ts=t[strict(t)].copy()
print('unrestrained strict DS1:',len(us),' trw40 strict DS1:',len(ts))
us['rank_key']=us.iptm; ts['rank_key']=ts.iptm
uu=us.nlargest(8,'rank_key'); tt=ts.nlargest(8,'rank_key')
cols=['model','iptm','confidence_score','n_contacts','n_DS1','n_DS2','purity','kora_sum','other_clash_2p0','worst_other_A']
print('\n-- unrestrained top 8\n',uu[cols].to_string(index=False))
print('\n-- trw40 top 8\n',tt[cols].to_string(index=False))
