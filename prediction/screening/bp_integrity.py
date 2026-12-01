"""Is the duplex still the duplex we asked for?

Karl's test: rather than describing the path, check that the expected Watson-
Crick pairing (strand M residue i with strand N residue L+1-i) is actually
present. A duplex that doubles back, frays or re-pairs elsewhere loses those
pairs. Criterion per pair: C1'-C1' distance in 8.5-12.0 A, the range seen in
intact B-DNA (median 10.5 A measured in both MD sets here).
"""
import os, sys
sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd

NUC = ['DA','DG','DT','DC']

def pairing(path):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);an=np.array(an);xyz=np.array(xyz,float)
    isd=np.isin(rn,NUC)
    dna=[c for c in dict.fromkeys(ch) if isd[ch==c].all()]
    if len(dna)!=2: return None
    a,b=dna
    c1={c:{int(r):x for r,x in zip(ri[(ch==c)&(an=="C1'")],xyz[(ch==c)&(an=="C1'")])} for c in (a,b)}
    L=max(c1[a])
    d=[]
    for i in sorted(c1[a]):
        j=L+1-i
        if j in c1[b]: d.append(np.linalg.norm(c1[a][i]-c1[b][j]))
    d=np.array(d)
    ok=(d>8.5)&(d<12.0)
    return dict(n_pairs=len(d), frac_paired=float(ok.mean()), n_broken=int((~ok).sum()),
                worst_pair_A=float(d.max()), median_pair_A=float(np.median(d)))

rows=[]
for arm,dirn in [('tet_strfree','ens/korab_tet_strfree60_s20'),
                 ('hex_b1','ens/korab_hex_alt100_b1'),
                 ('hex_b2','ens/korab_hex_alt100_b2')]:
    for p in sorted(glob.glob(os.path.join(dirn,'result_model_*.pdb'))):
        o=pairing(p)
        if o is None: continue
        o['arm']=arm; o['model']=int(re.search(r'model_(\d+)',p).group(1))
        rows.append(o)
pd.DataFrame(rows).to_csv('bp_integrity.csv', index=False)
print('done', len(rows))
