"""KorA to KorB-DBD interface, mapped on the unrestrained reference ensembles.

Chains: KorB fragment is 41 residues numbered 1-41, which maps to full-length
KorB 49-89 (offset +48). KorA is 97 residues. Contacts are heavy-atom pairs
below 4.5 A. Reported per KorA-KorB chain pair, with KorB residues renumbered
to full-length so they compare directly with the tetramer and hexamer arms.
"""
import os, sys
sys.path.append(os.getcwd())
import glob, re
from collections import Counter
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

NUC=['DA','DG','DT','DC']; OFF=48

def load(path):
    ch=[];ri=[];rn=[];an=[];xyz=[];bf=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip()); bf.append(float(l[60:66]))
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return (np.array(ch),np.array(ri),np.array(rn),np.array(an),np.array(xyz,float),np.array(bf))

def interface(path):
    ch,ri,rn,an,xyz,bf = load(path)
    isd=np.isin(rn,NUC)
    chains=list(dict.fromkeys(ch))
    frag=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==41]
    kora=[c for c in chains if not isd[ch==c].any() and ri[ch==c].max()==97]
    out=[]
    for b in frag:
        tb=cKDTree(xyz[ch==b]); rb=ri[ch==b]
        for a in kora:
            ta=cKDTree(xyz[ch==a]); ra=ri[ch==a]
            pairs=Counter()
            for k,js in enumerate(tb.query_ball_tree(ta,4.5)):
                for j in js:
                    pairs[(int(ra[j]), int(rb[k])+OFF)] += 1
            if pairs:
                out.append(dict(korb=b, kora=a, n_pairs=sum(pairs.values()),
                                n_respairs=len(pairs), pairs=pairs))
    return out

if __name__ == '__main__':
    rows=[]; percase={}
    for n in ('dbd1_kora1_dna20','dbd1_kora1_nodna','dbd2_kora2_dna40','dbd2_kora2_nodna'):
        meta=pd.read_csv(f'check_{n}.csv').set_index('model')
        agg=Counter(); nmod=0
        for p in sorted(glob.glob(f'ens/{n}/result_model_*.pdb')):
            m=int(re.search(r'model_(\d+)',p).group(1))
            ifs=interface(p)
            if not ifs: continue
            best=max(ifs, key=lambda x:x['n_pairs'])
            for pr in best['pairs']: agg[pr]+=1
            nmod+=1
            rows.append(dict(arm=n, model=m, n_atom_pairs=best['n_pairs'],
                             n_res_pairs=best['n_respairs'], iptm=float(meta.loc[m].iptm),
                             confidence=float(meta.loc[m].confidence_score)))
        percase[n]=(agg, nmod)
    pd.DataFrame(rows).to_csv('kab_ref_models.csv', index=False)
    out=[]
    for n,(agg,nmod) in percase.items():
        for (a,b),c in agg.items():
            out.append(dict(arm=n, kora_res=a, korb_res=b, n_models=c, frac=c/nmod))
    pd.DataFrame(out).to_csv('kab_ref_pairs.csv', index=False)
    for n,(agg,nmod) in percase.items():
        top=sorted(agg.items(), key=lambda x:-x[1])[:12]
        print('\n%s  (n=%d models)' % (n, nmod))
        print('  top KorA-KorB residue pairs (KorB numbered full-length):')
        for (a,b),c in top:
            print('    KorA %-3d - KorB %-3d  %5.1f%%' % (a,b,100*c/nmod))
