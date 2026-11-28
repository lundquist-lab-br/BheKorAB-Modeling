"""AlphaFold 3 cross-check of the KorA wedge: does AF3 seat a KorA dimer in the
DS1 cleft, and how far does the DS1 core sit from the DNA when it does?
Reads the AF3 job directories and writes af3_cleft.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import os, glob, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from collections import Counter

A=KORAB_DATA + "/KorA/AF3/folds_23nov"
JOBS=['bhe_korab_dimer',
      'bhe_korab_dimer_with_seubert_2003_dna_20bp',
      'bhe_korab_dimer_with_seubert_2003_dna_20bp_seed1',
      'bhe_korab_dimer_with_seubert_2003_dna_20bp_seed4',
      'bhe_korab_dimer_with_seubert_2003_dna_20bp_seed5',
      'bhe_korab_dimer_with_seubert_2003_dna_40bp',
      'bhe_kora_dimer_bhe_korb_tetramer_with_seubert_2003_dna_40bp',
      'bhe_korab_tetramer',
      'bhe_korab_tetramer_with_seubert_2003_dna',
      'bhe_korab_tetramer_with_60bp_seubert_2003_dna']
DNAFACE={4,27,50,51,52,56,58,59,60,63}
NUC={'DA','DT','DG','DC'}
def seg(r): return 'DS1' if r<=24 else ('DS2' if r<=48 else ('linker' if r<=60 else 'DBD'))
def read(p):
    ch=[];ri=[];rn=[];xyz=[]
    for l in open(p):
        if l.startswith('ATOM'):
            f=l.split()
            if f[2]=='H': continue
            ch.append(f[6]);ri.append(int(f[8]));rn.append(f[5])
            xyz.append((float(f[10]),float(f[11]),float(f[12])))
    return np.array(ch),np.array(ri),np.array(rn),np.array(xyz,float)
rows=[];segtot=Counter();kbres=Counter();kares=Counter()
for job in JOBS:
    for p in sorted(glob.glob(f'{A}/{job}/*model_*.cif')):
        ch,ri,rn,xyz=read(p)
        chains=list(dict.fromkeys(ch))
        isd=np.isin(rn,list(NUC))
        dna=[c for c in chains if isd[ch==c].all()]
        kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
        korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
        if not kora or not korb: continue
        mid=int(os.path.basename(p).split('model_')[1].split('.')[0])
        T={c:cKDTree(xyz[ch==c]) for c in chains}; R={c:ri[ch==c] for c in chains}
        X={c:xyz[ch==c] for c in chains}
        def npair(a,b,fa=None,fb=None):
            n=0
            for i,js in enumerate(T[a].query_ball_tree(T[b],4.5)):
                if fa and not fa(R[a][i]): continue
                for j in js:
                    if fb is None or fb(R[b][j]): n+=1
            return n
        o={'job':job,'model':mid,'n_kora':len(kora),'n_korb':len(korb),'dna_nt':int((ri[ch==dna[0]].max()) if dna else 0)}
        # KorB-KorB interfaces, find DS1 pairs
        ds1pairs=[]; ifc=[]
        for i in range(len(korb)):
            for j in range(i+1,len(korb)):
                a,b=korb[i],korb[j]
                d1=npair(a,b,lambda r:r<=24)+npair(b,a,lambda r:r<=24)
                d2=npair(a,b,lambda r:25<=r<=48)+npair(b,a,lambda r:25<=r<=48)
                if d1+d2>=30:
                    ifc.append('DS1' if d1>d2 else 'DS2')
                    if d1>d2: ds1pairs.append((a,b))
        o['korB_ifaces']=';'.join(ifc) if ifc else 'none'
        o['has_DS1']=int(len(ds1pairs)>0)
        # KorA-KorB contact map
        sc=Counter(); tot=0; faceB=0
        for a in kora:
            for b in korb:
                for i,js in enumerate(T[a].query_ball_tree(T[b],4.5)):
                    for j in js:
                        sc[seg(R[b][j])]+=1; segtot[seg(R[b][j])]+=1; tot+=1
                        kbres[int(R[b][j])]+=1; kares[int(R[a][i])]+=1
                        if R[a][i] in DNAFACE: faceB+=1
        o['korA_korB_contacts']=tot
        o['frac_via_DNAface']=round(faceB/tot,3) if tot else np.nan
        for k in ('DS1','DS2','linker','DBD'): o['kAonB_'+k]=sc[k]
        # seated in a DS1 cleft?
        seated=0; best=0
        for (a,b) in ds1pairs:
            n1=sum(npair(k,a,None,lambda r:49<=r<=60) for k in kora)
            n2=sum(npair(k,b,None,lambda r:49<=r<=60) for k in kora)
            if min(n1,n2)>=5: seated=1; best=max(best,min(n1,n2))
        o['cleft_seated']=seated; o['cleft_linker_min']=best
        # angle between KorA DNA face and KorB contact centroid
        allA=np.vstack([X[a] for a in kora]); allAr=np.concatenate([R[a] for a in kora])
        cA=allA.mean(0); cf=allA[np.isin(allAr,list(DNAFACE))].mean(0)
        cB=np.vstack([X[b] for b in korb]).mean(0)
        v1=cf-cA; v2=cB-cA
        o['angle_face_vs_korB']=round(float(np.degrees(np.arccos(np.dot(v1,v2)/np.linalg.norm(v1)/np.linalg.norm(v2)))),1)
        if dna:
            td=cKDTree(np.vstack([X[c] for c in dna]))
            core=np.vstack([X[b][R[b]<=24] for b in korb])
            o['DS1_core_to_DNA_min']=round(float(td.query(core)[0].min()),1)
        js=p.replace('model_','summary_confidences_').replace('.cif','.json')
        if os.path.exists(js):
            j=json.load(open(js)); o['rank']=j.get('ranking_score'); o['iptm']=j.get('iptm')
        rows.append(o)
df=pd.DataFrame(rows); df.to_csv('af3_cleft.csv',index=False)
g=df.groupby('job').agg(n=('model','size'),kora=('n_kora','first'),korb=('n_korb','first'),dna=('dna_nt','first'),
    seated=('cleft_seated','sum'), hasDS1=('has_DS1','sum'),
    contacts=('korA_korB_contacts','median'), angle=('angle_face_vs_korB','median'),
    face=('frac_via_DNAface','median'), ds1dna=('DS1_core_to_DNA_min','median'), rank=('rank','max'))
print(g.to_string())
print('\npooled segment share of KorA-KorB contacts (AF3):')
t=sum(segtot.values())
for k in ('DS1','DS2','linker','DBD'): print('  %-7s %5.1f%%  (%d)'%(k,100*segtot[k]/t,segtot[k]))
print('\ntop KorB residues contacted by KorA:',', '.join('%d(%d)'%(k,v) for k,v in kbres.most_common(12)))
print('top KorA residues contacting KorB:',', '.join('%d(%d)'%(k,v) for k,v in kares.most_common(12)))