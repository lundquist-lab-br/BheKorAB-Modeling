import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np, pandas as pd, glob, os, re, sys
from scipy.spatial import cKDTree
P=KORAB_DATA + "/KorA/Boltz2"
ENS=['KorAB_tetramer_DNA_Seubert-pdb-files','KorAB_tetramer_DNA_Seubert-resubmit-pdb-files',
     'KorAB_tetramer_DNA_Seubert-resubmit-resubmit-pdb-files',
     'KorAB_tetramer_DNA_Seubert-resubmit-resubmit-resubmit-pdb-files',
     'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files','KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
ACC={('DA','N3'),('DG','N3'),('DT','O2'),('DC','O2')}
NUC=['DA','DG','DT','DC']
DS1=(1,24); DS2=(25,48); IFACE_MIN=30     # heavy-atom contacts <4.5 A within residues 1-48

def parse(path):
    ch=[];ri=[];rn=[];an=[];xyz=[];bf=[]
    for l in open(path):
        if l.startswith(('ATOM  ','HETATM')):
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip()); bf.append(float(l[60:66]))
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return (np.array(ch),np.array(ri),np.array(rn),np.array(an),np.array(xyz,dtype=float),np.array(bf))

def screen(path):
    ch,ri,rn,an,xyz,bf=parse(path)
    isdna=np.isin(rn,NUC)
    chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if (~isdna[ch==c]).all() and ri[ch==c].max()==89]
    kora=[c for c in chains if (~isdna[ch==c]).all() and ri[ch==c].max()==97]
    t=cKDTree(xyz); pr=np.array(sorted(t.query_pairs(4.5)),dtype=int).reshape(-1,2)
    same=(ch[pr[:,0]]==ch[pr[:,1]]); dres=np.abs(ri[pr[:,0]]-ri[pr[:,1]])
    nb=pr[~(same&(dres<=1))]
    d=np.linalg.norm(xyz[nb[:,0]]-xyz[nb[:,1]],axis=1)
    inter=(ch[nb[:,0]]!=ch[nb[:,1]]); pdm=(isdna[nb[:,0]]^isdna[nb[:,1]])
    o={'n_korb':len(korb),'n_kora':len(kora),
       'n_clash20':int((d<2.0).sum()),'n_clash18':int((d<1.8).sum()),'n_clash15':int((d<1.5).sum()),
       'n_clash20_protein_dna':int(((d<2.0)&pdm).sum()),
       'min_dist_A':round(float(d.min()),2) if len(d) else np.nan,
       'mean_plddt':round(float(bf[~isdna].mean()),2),'dna_plddt':round(float(bf[isdna].mean()),2) if isdna.any() else np.nan}
    # worst contact
    if len(d):
        k=int(np.argmin(d)); i,j=nb[k]
        o['worst_contact']=f'{ch[i]}:{rn[i]}{ri[i]}:{an[i]} -- {ch[j]}:{rn[j]}{ri[j]}:{an[j]}'
        o['worst_type']=('protein-DNA' if isdna[i]^isdna[j] else ('DNA-DNA' if isdna[i] else 'protein-protein'))
    # RGR in the minor groove, every KorB chain
    acc=xyz[np.array([(r,a) in ACC for r,a in zip(rn,an)])] if isdna.any() else np.empty((0,3))
    g67=[];r68=[];rgrclash=0
    for c in korb:
        m=(ch==c)&(ri==67)&(an=='CA')
        g67.append(float(np.linalg.norm(acc-xyz[m][0],axis=1).min()) if (m.any() and len(acc)) else np.nan)
        m2=(ch==c)&(ri==68)&np.isin(an,['NE','NH1','NH2'])
        r68.append(float(np.linalg.norm(acc[None]-xyz[m2][:,None],axis=2).min()) if (m2.any() and len(acc)) else np.nan)
        if len(nb):
            inm=((ch[nb]==c)&(ri[nb]>=66)&(ri[nb]<=68)).any(1)
            rgrclash+=int(((d<2.0)&inm).sum())
    o['g67_max']=round(float(np.nanmax(g67)),2) if g67 else np.nan
    o['arg68_max']=round(float(np.nanmax(r68)),2) if r68 else np.nan
    o['rgr_in_groove']=bool(g67) and np.nanmax(g67)<=5.5
    o['n_clash20_in_RGR']=rgrclash
    # KorB-KorB interfaces, classified DS1 / DS2
    labels=[]; det=[]
    for a_ in range(len(korb)):
        for b_ in range(a_+1,len(korb)):
            ca,cb=korb[a_],korb[b_]
            m=((ch[nb[:,0]]==ca)&(ch[nb[:,1]]==cb))|((ch[nb[:,0]]==cb)&(ch[nb[:,1]]==ca))
            if not m.any(): continue
            ra=ri[nb[m][:,0]]; rb=ri[nb[m][:,1]]
            keep=(ra<=48)&(rb<=48)
            n=int(keep.sum())
            if n<IFACE_MIN: continue
            ra=ra[keep]; rb=rb[keep]
            n1=int(((ra<=DS1[1])&(rb<=DS1[1])).sum())
            n2=int(((ra>=DS2[0])&(rb>=DS2[0])).sum())
            lab='DS1' if n1>n2 else ('DS2' if n2>n1 else 'ambiguous')
            labels.append(lab); det.append(f'{ca}{cb}:{lab}({n};{n1}/{n2})')
    o['n_korb_interfaces']=len(labels)
    o['interfaces']='|'.join(det)
    o['has_DS1']='DS1' in labels; o['has_DS2']='DS2' in labels
    o['both_modes']=o['has_DS1'] and o['has_DS2']
    return o

for ens in ENS:
    dirp=os.path.join(P,ens)
    met=pd.read_csv(glob.glob(os.path.join(dirp,'metrics_*.csv'))[0])
    rows=[]
    for p in sorted(glob.glob(os.path.join(dirp,'result_model_*.pdb'))):
        r=screen(p); r['model']=int(re.search(r'result_model_(\d+)',os.path.basename(p)).group(1))
        r['path']=p; r['ensemble']=ens; rows.append(r)
    s=pd.DataFrame(rows).merge(met[['model','confidence_score','ptm','iptm','protein_iptm','complex_plddt','complex_ipde']],on='model')
    tag=ens.replace('-pdb-files','')
    s.to_csv(f'screen3_{tag}.csv',index=False)
    print(f'{tag}: n={len(s)} korB={s.n_korb.iloc[0]} korA={s.n_kora.iloc[0]} '
          f'clash-free={int((s.n_clash20==0).sum())} RGR={int(s.rgr_in_groove.sum())} '
          f'bothmodes={int(s.both_modes.sum())} conf={s.confidence_score.min():.3f}-{s.confidence_score.max():.3f}', flush=True)
print('DONE')
