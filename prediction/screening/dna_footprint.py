import glob,re,sys,numpy as np,pandas as pd
from scipy.spatial import cKDTree
D,OUT=sys.argv[1],sys.argv[2]
NUC=['DA','DG','DT','DC']
rows=[]
for path in sorted(glob.glob(D+'/**/result_model_*.pdb',recursive=True)):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]);ri.append(int(l[22:26]));rn.append(l[17:20].strip())
            an.append(l[12:16].strip());xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);an=np.array(an);xyz=np.array(xyz,float)
    isd=np.isin(rn,NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
    dna=[c for c in chains if isd[ch==c].all()]
    dmask=np.isin(ch,dna); dkey=np.array([f"{c}{r}" for c,r in zip(ch[dmask],ri[dmask])])
    td=cKDTree(xyz[dmask]); ntot=len(set(dkey))
    def cov(cs):
        if not cs: return 0
        p=xyz[np.isin(ch,cs)]
        idx=set()
        for js in cKDTree(p).query_ball_tree(td,4.5):
            idx.update(js)
        return len(set(dkey[list(idx)])) if idx else 0
    o={'model':int(re.search(r'result_model_(\d+)',path).group(1)),'dna_res_total':ntot,
       'dna_cov_korA':cov(kora),'dna_cov_korB':cov(korb)}
    o['dna_free']=ntot-len(set(dkey[list({j for cs in [kora+korb] for js in cKDTree(xyz[np.isin(ch,cs)]).query_ball_tree(td,4.5) for j in js}) ]))
    d68=[]
    for c in korb:
        g=xyz[(ch==c)&np.isin(ri,[66,67,68])]
        if len(g): d68.append(float(td.query(g)[0].min()))
    o['rgr_min_dist']=round(float(np.min(d68)),2); o['rgr_max_dist']=round(float(np.max(d68)),2)
    dbd=[]
    for c in korb:
        g=xyz[(ch==c)&(ri>=61)]
        if len(g): dbd.append(float(td.query(g)[0].min()))
    o['dbd_min_dist']=round(float(np.min(dbd)),2)
    rows.append(o)
df=pd.DataFrame(rows).sort_values('model'); df.to_csv(OUT,index=False)
print(df.describe().loc[['50%','min','max']].round(2).to_string())
