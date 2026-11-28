import glob,os,re,sys,numpy as np,pandas as pd
from scipy.spatial import cKDTree
D,Y,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
NUC=['DA','DG','DT','DC']; ACC={('DA','N3'),('DG','N3'),('DT','O2'),('DC','O2')}
CONS=[(a,int(b),c,int(d),float(e)) for a,b,c,d,e in
      re.findall(r'token1: \[(\w), (\d+)\]\s*\n\s*token2: \[(\w), (\d+)\]\s*\n\s*max_distance: ([\d.]+)',open(Y).read())]
def axis_of(p):
    c=p.mean(0); v=np.linalg.svd(p-c,full_matrices=False)[2][0]; return v/np.linalg.norm(v)
rows=[]
for path in sorted(glob.glob(D+'/**/result_model_*.pdb',recursive=True)):
    ch=[];ri=[];rn=[];an=[];xyz=[];bf=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]);ri.append(int(l[22:26]));rn.append(l[17:20].strip())
            an.append(l[12:16].strip());bf.append(float(l[60:66]))
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);an=np.array(an);xyz=np.array(xyz,float);bf=np.array(bf)
    isd=np.isin(rn,NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
    dna=[c for c in chains if isd[ch==c].all()]
    T={c:cKDTree(xyz[ch==c]) for c in chains}; R={c:ri[ch==c] for c in chains}; X={c:xyz[ch==c] for c in chains}
    o={'model':int(re.search(r'result_model_(\d+)',path).group(1)),
       'n_korB':len(korb),'n_korA':len(kora),'n_dna':len(dna)}
    sat=0;dists=[]
    for a,r1,b,r2,md in CONS:
        if a not in T or b not in T: continue
        p1=X[a][R[a]==r1]; p2=X[b][R[b]==r2]
        if not len(p1) or not len(p2): continue
        d=float(cKDTree(p2).query(p1)[0].min()); dists.append(d); sat+= d<=md
    o['constraints_satisfied']=sat; o['constraints_total']=len(dists)
    o['constraint_dist_median']=round(float(np.median(dists)),2); o['constraint_dist_max']=round(float(np.max(dists)),2)
    tops=[]
    for i in range(len(korb)-1):
        a,b=korb[i],korb[i+1]; d1=d2=0
        for k,js in enumerate(T[a].query_ball_tree(T[b],4.5)):
            for j in js:
                for r in (R[a][k],R[b][j]):
                    if r<=24: d1+=1
                    elif r<=48: d2+=1
        tops.append(('DS1' if d1>d2 else 'DS2') if d1+d2>=30 else '-')
    o['topology']='-'.join(tops) if tops else '-'
    seated=0
    for i in range(min(len(kora)//2,len(korb)//2)):
        g,h=kora[2*i],kora[2*i+1]; x,y=korb[2*i],korb[2*i+1]; n=[]
        for b in (x,y):
            c=0
            for a in (g,h):
                for k,js in enumerate(T[a].query_ball_tree(T[b],4.5)):
                    c+=sum(1 for j in js if 49<=R[b][j]<=60)
            n.append(c)
        seated+= int(min(n)>=5)
    o['clefts_occupied']=seated
    acc=xyz[np.array([(r,a2) in ACC for r,a2 in zip(rn,an)])] if isd.any() else np.empty((0,3))
    ta=cKDTree(acc) if len(acc) else None; eng=0
    for c in korb:
        g=X[c][np.isin(R[c],[66,67,68])]
        if len(g) and ta is not None and ta.query(g)[0].min()<4.0: eng+=1
    o['rgr_engaged']=eng
    if dna:
        dax=axis_of(np.vstack([X[c] for c in dna])); ang=[]
        for c in korb:
            ca=X[c][(R[c]<=48)&(an[ch==c]=='CA')]
            if len(ca)>=10: ang.append(float(np.degrees(np.arccos(abs(float(np.dot(axis_of(ca),dax)))))))
        o['tilt_mean']=round(float(np.mean(ang)),1); o['tilt_max']=round(float(np.max(ang)),1)
        a0=dna[0]; p=X[a0][an[ch==a0]=='P']
        o['dna_straight']=round(float(np.linalg.norm(p[-1]-p[0])/(3.34*(len(p)-1))),3) if len(p)>1 else np.nan
    t=cKDTree(xyz); pr=np.array(sorted(t.query_pairs(4.5)),dtype=int).reshape(-1,2)
    same=(ch[pr[:,0]]==ch[pr[:,1]]); dr=np.abs(ri[pr[:,0]]-ri[pr[:,1]])
    nb=pr[~(same&(dr<=1))]; dd=np.linalg.norm(xyz[nb[:,0]]-xyz[nb[:,1]],axis=1)
    o['clash20']=int((dd<2.0).sum()); o['worst_A']=round(float(dd.min()),2)
    o['plddt_prot']=round(float(bf[~isd].mean()),1)
    rows.append(o)
df=pd.DataFrame(rows).sort_values('model')
mm=[p for p in glob.glob(D+'/**/metrics.csv',recursive=True)]
if mm:
    m=pd.read_csv(mm[0]); k=[c for c in m.columns if 'model' in c.lower()]
    if k:
        m['model']=m[k[0]].astype(str).str.extract(r'(\d+)').astype(float)
        keep=['model']+[c for c in ['confidence_score','iptm','ptm'] if c in m.columns]
        df=df.merge(m[keep].dropna(subset=['model']).assign(model=lambda d:d.model.astype(int)),on='model',how='left')
df.to_csv(OUT,index=False)
print("n_models",len(df))
print(df.head(3).to_string(index=False))
