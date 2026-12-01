"""Where along the duplex does each KorB hook sit, and how far apart are neighbours?

Karl's observation: in the hexamer the central KorB DBDs appear to bind side by
side in the same groove, while in the tetramer consecutive DBDs are separated by
a major groove. Measured as the base-pair index nearest each chain's Arg66/68
guanidinium, then the spacing in bp between protomers adjacent along the rod.
The cis MD benchmark for Arg68 footprint spacing is 9-11 bp.
"""
import os, sys
sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd
from model_curv import bp_centres

NUC=['DA','DG','DT','DC']; GUAN={'NE','NH1','NH2'}

def spacing(path, chain_path):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    ch=np.array(ch);ri=np.array(ri);rn=np.array(rn);an=np.array(an);xyz=np.array(xyz,float)
    C=bp_centres(path)
    if C is None: return None
    pos={}
    for c in dict.fromkeys(ch):
        g=xyz[(ch==c)&np.isin(ri,[66,68])&np.isin(an,list(GUAN))]
        if not len(g): continue
        d=np.linalg.norm(C[:,None,:]-g[None,:,:],axis=2)
        i,j=np.unravel_index(np.argmin(d), d.shape)
        pos[c]=(i+1, float(d[i,j]))
    order=chain_path.split('-') if isinstance(chain_path,str) and chain_path else []
    gaps=[]
    for a,b in zip(order[:-1], order[1:]):
        if a in pos and b in pos: gaps.append(abs(pos[a][0]-pos[b][0]))
    return dict(bp_positions=','.join('%s:%d' % (c,pos[c][0]) for c in order if c in pos),
                hook_dna_dist=','.join('%.1f'%pos[c][1] for c in order if c in pos),
                gaps=','.join(str(g) for g in gaps),
                gap_min=min(gaps) if gaps else np.nan,
                gap_median=float(np.median(gaps)) if gaps else np.nan)

fs=pd.read_csv('final_screen.csv').set_index(['arm','model'])
rows=[]
for arm,d in [('tet_strfree','ens/korab_tet_strfree60_s20'),
              ('hex_b1','ens/korab_hex_alt100_b1'),
              ('hex_b2','ens/korab_hex_alt100_b2')]:
    for p in sorted(glob.glob(os.path.join(d,'result_model_*.pdb'))):
        m=int(re.search(r'model_(\d+)',p).group(1))
        if (arm,m) not in fs.index: continue
        cp=fs.loc[(arm,m),'chain_path']
        o=spacing(p, cp)
        if o is None: continue
        o['arm']=arm; o['model']=m; rows.append(o)
pd.DataFrame(rows).to_csv('hook_spacing.csv', index=False)
print('done', len(rows))
