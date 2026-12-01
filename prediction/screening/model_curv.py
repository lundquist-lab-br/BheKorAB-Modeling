"""Base-pair centre axis of a predicted duplex, for the curvature measures.

`bp_centres(path)` returns the curve of base-pair centres of a two-strand model:
the midpoint of the paired C1' atoms, pairing residue i of the first strand with
L+1-i of the second. Returns None unless the model has exactly two all-nucleotide
chains, so it is safe to map over a mixed ensemble.

Imported by `curv_models.py`, `hook_spacing.py`, `selfapproach.py` and
`hex_v1_v2_compare.py`. The radius itself is fitted in `curvature.py` (window
radii, used for the first pass) or `curv_compare.py` (smoothed 20 bp span, used
for everything model-to-MD).
"""
import os, sys
sys.path.append(os.getcwd())
import glob, re
import numpy as np, pandas as pd
from curvature import fit_circle, window_radii

NUC = ['DA','DG','DT','DC']

def bp_centres(path):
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
    cen={i:0.5*(c1[a][i]+c1[b][L+1-i]) for i in sorted(c1[a]) if L+1-i in c1[b]}
    return np.array([cen[k] for k in sorted(cen)])
