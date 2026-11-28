import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np, pandas as pd, os, shutil
from scipy.spatial import cKDTree
ROOT=KORAB_DATA + "/KorA/Boltz2"
OUT=os.path.join(ROOT,'selected_21nov')
NUC=['DA','DG','DT','DC']
def parse(path):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    with open(path) as fh:
        for l in fh:
            if l.startswith(('ATOM  ','HETATM')):
                ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
                an.append(l[12:16].strip())
                xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return np.array(ch),np.array(ri),np.array(rn),np.array(an),np.array(xyz,dtype=float)
def worst(path):
    ch,ri,rn,an,xyz=parse(path)
    t=cKDTree(xyz); pr=np.array(sorted(t.query_pairs(2.0)),dtype=int).reshape(-1,2)
    same=(ch[pr[:,0]]==ch[pr[:,1]]); dres=np.abs(ri[pr[:,0]]-ri[pr[:,1]])
    pr=pr[~(same&(dres<=1))]
    if not len(pr): return '', ''
    d=np.linalg.norm(xyz[pr[:,0]]-xyz[pr[:,1]],axis=1); k=int(np.argmin(d)); i,j=pr[k]
    desc=f'{ch[i]}:{rn[i]}{ri[i]}:{an[i]} -- {ch[j]}:{rn[j]}{ri[j]}:{an[j]}'
    isdna=np.isin(rn,NUC)
    kind=('protein-DNA' if isdna[i]^isdna[j] else ('DNA-DNA' if isdna[i] else 'protein-protein'))
    inrgr=any((ch[x] in ('C','D')) and 66<=ri[x]<=68 for x in (i,j))
    return desc, kind+(' (RGR)' if inrgr else '')
B=pd.read_csv('screen2_KorAx2_KorBx2_DNA.csv')
rgr=B[B.rgr_in_groove].copy()
w=[worst(p) for p in rgr.path]
rgr['worst_contact']=[x[0] for x in w]; rgr['worst_contact_type']=[x[1] for x in w]
BINS=[('KorAx2_KorBx2_DNA_RGR_clash_1.0-1.5', (rgr.min_dist_A>=1.0)&(rgr.min_dist_A<1.5)),
      ('KorAx2_KorBx2_DNA_RGR_clash_under1.0', rgr.min_dist_A<1.0)]
cols=['rank','model','confidence_score','iptm','protein_iptm','mean_plddt','dna_plddt','g67_max','arg68_max',
      'min_dist_A','n_clash20','n_clash18','n_clash15','n_clash20_in_RGR','n_clash20_protein_dna',
      'worst_contact','worst_contact_type','path']
for name,mask in BINS:
    d=os.path.join(OUT,name); os.makedirs(d,exist_ok=True)
    for f in os.listdir(d): os.remove(os.path.join(d,f))
    s=rgr[mask].sort_values('confidence_score',ascending=False).copy(); s['rank']=range(1,len(s)+1)
    for _,r in s.iterrows():
        shutil.copy(r.path, os.path.join(d,f"rank{int(r['rank']):02d}_model{int(r.model)}_conf{r.confidence_score:.3f}_worst{r.min_dist_A:.2f}A.pdb"))
    s[cols].to_csv(os.path.join(OUT,f'selection_{name.split("DNA_")[1]}.csv'),index=False)
    print(name, len(s), 'models; worst-contact types:', s.worst_contact_type.value_counts().to_dict())
# add the four >=1.5 A models that were held back only for a mild contact inside the RGR
d=os.path.join(OUT,'KorAx2_KorBx2_DNA_RGR_ranked')
extra=rgr[(rgr.min_dist_A>=1.5)&(rgr.n_clash20_in_RGR>0)].sort_values('confidence_score',ascending=False)
for _,r in extra.iterrows():
    shutil.copy(r.path, os.path.join(d,f"alt_model{int(r.model)}_conf{r.confidence_score:.3f}_worst{r.min_dist_A:.2f}A_rgrcontact.pdb"))
rgr.sort_values('confidence_score',ascending=False)[cols[1:]].to_csv(os.path.join(OUT,'rgr50_all_with_worst_contact.csv'),index=False)
print('added to best folder:', list(extra.model))
print(rgr.groupby(pd.cut(rgr.min_dist_A,[0,1.0,1.5,2.0])).size().to_string())
