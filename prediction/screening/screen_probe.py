import os, sys; sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from rod_screen import screen
from groove_fn import groove

D = 'ens/korab_strfree_probe5'
meta = pd.read_csv('check_probe5.csv').set_index('model')
NUC = ['DA','DG','DT','DC']
rows=[]
for p in sorted(glob.glob(os.path.join(D,'result_model_*.pdb'))):
    m=int(re.search(r'result_model_(\d+)',p).group(1))
    o=screen(p); o.update(groove(p)); o['model']=m
    o['confidence']=float(meta.loc[m].confidence_score); o['iptm']=float(meta.loc[m].iptm)

    # KorA pairing + per-position engagement, same logic as kora_pairing.py
    ch=[];ri=[];rn=[];xyz=[]
    for l in open(p):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);xyz=np.array(xyz,float)
    isd=np.isin(rn,NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
    T={c:cKDTree(xyz[ch==c]) for c in chains}; R={c:ri[ch==c] for c in chains}
    def best(a):
        sc={}
        for b in korb:
            link=tot=0
            for k,js in enumerate(T[b].query_ball_tree(T[a],4.5)):
                tot+=len(js)
                if 49<=R[b][k]<=60: link+=len(js)
            sc[b]=(link,tot)
        bl=max(sc,key=lambda b:(sc[b][0],sc[b][1]))
        return (bl if sc[bl][0]+sc[bl][1]>=5 else None, sc[bl][0])
    path=o.get('chain_path','')
    pp=path.split('-') if path else []
    engaged=set(); cls=[]
    for i in range(0,len(kora)-1,2):
        a1,a2=kora[i],kora[i+1]
        p1,l1=best(a1); p2,l2=best(a2)
        if p1 and l1>=5: engaged.add(p1)
        if p2 and l2>=5: engaged.add(p2)
        if len(pp)==4 and p1 and p2:
            ds1a,ds1b={pp[0],pp[1]},{pp[2],pp[3]}
            cls.append('cis' if ({p1,p2}<=ds1a or {p1,p2}<=ds1b) else 'straddle')
        else: cls.append('n/a')
    o['pairing']=','.join(cls)
    if len(pp)==4:
        o['term_engaged']=sum(c in engaged for c in (pp[0],pp[3]))
        o['int_engaged']=sum(c in engaged for c in (pp[1],pp[2]))
        o['n_engaged']=len(engaged & set(pp))
    rows.append(o)
df=pd.DataFrame(rows)
df.to_csv('probe5_screen.csv',index=False)
cols=['model','confidence','iptm','rod_valid','topology','chain_path','hooks45','pairing',
      'term_engaged','int_engaged','dna_straight','kora_major','hard_clash','plddt']
print(df[[c for c in cols if c in df.columns]].to_string(index=False))
