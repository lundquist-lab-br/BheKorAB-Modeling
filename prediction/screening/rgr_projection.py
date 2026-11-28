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
    dxyz=xyz[np.isin(ch,dna)]
    c0=dxyz.mean(0); ax=np.linalg.svd(dxyz-c0,full_matrices=False)[2][0]; ax/=np.linalg.norm(ax)
    s=(dxyz-c0)@ax; lo,hi=s.min(),s.max(); L=hi-lo
    m=int(re.search(r'result_model_(\d+)',path).group(1))
    # KorA footprint span along axis
    ka=xyz[np.isin(ch,kora)]; td=cKDTree(dxyz)
    near=td.query_ball_point(ka,4.5); hit=sorted({j for js in near for j in js})
    ksp=((dxyz[hit]-c0)@ax) if hit else np.array([np.nan])
    for c in korb:
        g=xyz[(ch==c)&np.isin(ri,[66,67,68])]
        if not len(g): continue
        p=g.mean(0); t=float((p-c0)@ax)
        perp=float(np.linalg.norm((p-c0)-t*ax))
        rows.append({'model':m,'chain':c,'frac':round((t-lo)/L,3),'inside':int(lo<=t<=hi),
                     'overhang_A':round(0.0 if lo<=t<=hi else (t-hi if t>hi else lo-t),1),
                     'perp_A':round(perp,1),
                     'korA_frac_lo':round((np.nanmin(ksp)-lo)/L,3),'korA_frac_hi':round((np.nanmax(ksp)-lo)/L,3),
                     'duplex_len_A':round(L,1)})
df=pd.DataFrame(rows); df.to_csv(OUT,index=False)
print("n RGR instances",len(df),"| inside duplex span:",int(df.inside.sum()),"(%.0f%%)"%(100*df.inside.mean()))
print(df[['frac','overhang_A','perp_A','korA_frac_lo','korA_frac_hi','duplex_len_A']].describe().loc[['25%','50%','75%','max']].round(2).to_string())
