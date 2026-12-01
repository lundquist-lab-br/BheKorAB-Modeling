"""Strict re-screen of the free-terminal arm.

Three fixes over the first pass:

1. AT-HOOK INSERTION. hooks45 asked whether ANY atom of residues 66-68 lay
   within 4.5 A of a minor-groove acceptor, which a backbone atom can satisfy
   while the arginine points away. Insertion is redefined as a GUANIDINIUM
   nitrogen (NE, NH1, NH2) of Arg66 or Arg68 within hydrogen-bonding distance
   of a minor-groove acceptor (purine N3, pyrimidine O2). 3.5 A is the primary
   cutoff, 4.0 A reported alongside for sensitivity.

2. CLASHES. hard_clash counts only backbone-backbone pairs below 2.0 A, so
   side-chain overlaps were invisible. n_clash (every non-bonded pair below
   2.0 A) is the criterion here, matching the project's tier-1 definition.

3. KorA MAJOR-GROOVE ENGAGEMENT. Reported per dimer: a dimer is engaged when
   BOTH protomers make at least 3 contacts below 4.0 A between the reading
   face (Gln4, Arg27, Thr50, Gln51, Arg52, Arg56, Trp58, Ala59, Asp60, Tyr63)
   and major-groove base edge atoms.
"""
import os, sys; sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
MINOR_ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
MAJOR = {('DA','N7'),('DA','N6'),('DA','C5'),('DG','N7'),('DG','O6'),
         ('DT','O4'),('DT','C7'),('DT','C5M'),('DC','N4'),('DC','C5')}
READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
GUAN = {'NE', 'NH1', 'NH2'}
KORB = 'MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT'
assert KORB[65] == 'R' and KORB[66] == 'G' and KORB[67] == 'R', KORB[65:68]   # RGR at 66-68

def strict(path):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);an=np.array(an);xyz=np.array(xyz,float)
    isd=np.isin(rn,NUC); chains=list(dict.fromkeys(ch))
    korb=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==89]
    kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
    dna=[c for c in chains if isd[ch==c].all()]
    dmask=np.isin(ch,dna)
    accm = dmask & np.array([(r,a) in MINOR_ACC for r,a in zip(rn,an)])
    majm = dmask & np.array([(r,a) in MAJOR for r,a in zip(rn,an)])
    tacc = cKDTree(xyz[accm]) if accm.any() else None
    tmaj = cKDTree(xyz[majm]) if majm.any() else None
    o={}

    # ---- 1. guanidinium insertion, per KorB chain
    d_per=[]
    for c in korb:
        sel = (ch==c) & np.isin(ri,[66,68]) & np.isin(an,list(GUAN))
        p = xyz[sel]
        d_per.append(float(tacc.query(p)[0].min()) if (len(p) and tacc) else np.nan)
    d_per=np.array(d_per,float)
    o['hooks_ins35']=int((d_per<3.5).sum()); o['hooks_ins40']=int((d_per<4.0).sum())
    o['hook_guan_max']=round(float(np.nanmax(d_per)),2)
    o['hook_guan_per_chain']=','.join('%.2f'%d for d in d_per)

    # ---- 2. every non-bonded contact below 2.0 A
    pr=np.array(sorted(cKDTree(xyz).query_pairs(2.0)),dtype=int).reshape(-1,2)
    same=(ch[pr[:,0]]==ch[pr[:,1]])&(np.abs(ri[pr[:,0]]-ri[pr[:,1]])<=1)
    pr=pr[~same]
    o['n_clash']=len(pr)
    o['worst_A']=round(float(np.linalg.norm(xyz[pr[:,0]]-xyz[pr[:,1]],axis=1).min()),2) if len(pr) else np.nan

    # ---- 3. KorA major-groove reading, per dimer
    per=[]
    for c in kora:
        sel=(ch==c)&np.isin(ri,READFACE); p=xyz[sel]
        per.append(sum(len(x) for x in tmaj.query_ball_point(p,4.0)) if (len(p) and tmaj) else 0)
    dim=[]
    for i in range(0,len(kora)-1,2):
        dim.append((per[i],per[i+1]))
    o['dimers_engaged']=sum(1 for a,b in dim if a>=3 and b>=3)
    o['dimer_major']=';'.join('%d/%d'%d for d in dim)
    o['kora_major_total']=sum(per)
    return o

D='ens/korab_tet_strfree60_s20'
base=pd.read_csv('s20_screen.csv').set_index('model')
rows=[]
for p in sorted(glob.glob(os.path.join(D,'result_model_*.pdb'))):
    m=int(re.search(r'result_model_(\d+)',p).group(1))
    o=strict(p); o['model']=m
    for k in ('rod_valid','topology','hooks45','dna_straight','confidence','iptm','term_engaged','pairing'):
        o[k]=base.loc[m,k]
    rows.append(o)
df=pd.DataFrame(rows)
df.to_csv('s20_strict.csv',index=False)

print('n=%d' % len(df))
print('old hooks45==4           : %d' % (df.hooks45==4).sum())
print('strict insertion (3.5 A) : %d have 4/4, %d have >=3' % ((df.hooks_ins35==4).sum(), (df.hooks_ins35>=3).sum()))
print('strict insertion (4.0 A) : %d have 4/4' % (df.hooks_ins40==4).sum())
print('no contact below 2.0 A   : %d' % (df.n_clash==0).sum())
print('both KorA dimers engaged : %d | at least one: %d' % ((df.dimers_engaged==2).sum(), (df.dimers_engaged>=1).sum()))
print('valid open rod           : %d' % (df.rod_valid==1).sum())
f=df[(df.rod_valid==1)&(df.hooks_ins35==4)&(df.n_clash==0)&(df.dimers_engaged>=1)]
print('\nALL FOUR criteria: %d' % len(f))
f2=df[(df.rod_valid==1)&(df.hooks_ins35>=3)&(df.n_clash==0)&(df.dimers_engaged>=1)]
print('relaxed to >=3 hooks inserted: %d' % len(f2))
