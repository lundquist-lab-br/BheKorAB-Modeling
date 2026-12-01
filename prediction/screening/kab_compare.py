"""KorA-to-KorB interface compared WITH and WITHOUT the oligomerisation domain.

The DBD-only reference runs use a 41-residue KorB fragment numbered 1-41 that
maps to full-length 49-89 (offset +48). The full-length runs use 1-89 with no
offset. This script detects which it is from the maximum residue index and
renumbers so both report full-length KorB numbering.

To keep the comparison like-for-like, KorA contacts are counted ONLY against
KorB residues 49-89 in the full-length constructs, since the fragment has no
other residues to offer. Contacts the oligomerisation domain makes to KorA are
counted separately as `n_olig` rather than being silently merged in.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import Counter
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
CUT = 4.5
DBD_LO = 49          # fragment start in full-length numbering


def load(path):
    ch=[];ri=[];rn=[];an=[];xyz=[]
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip()!='H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return (np.array(ch),np.array(ri),np.array(rn),np.array(an),np.array(xyz,float))


def interface(path):
    ch, ri, rn, an, xyz = load(path)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    prot = [c for c in chains if not isd[ch == c].any()]
    kora = [c for c in prot if ri[ch == c].max() == 97]
    korb, offs = [], {}
    for c in prot:
        m = ri[ch == c].max()
        if m == 41:   korb.append(c); offs[c] = 48      # DBD fragment
        elif m == 89: korb.append(c); offs[c] = 0       # full length
    out = []
    for b in korb:
        selb = ch == b
        tb = cKDTree(xyz[selb]); rb = ri[selb] + offs[b]
        for a in kora:
            sela = ch == a
            ta = cKDTree(xyz[sela]); ra = ri[sela]
            pairs = Counter(); n_olig = 0
            for k, js in enumerate(tb.query_ball_tree(ta, CUT)):
                if not js:
                    continue
                if rb[k] < DBD_LO:
                    n_olig += len(js)            # oligomerisation domain to KorA
                    continue
                for j in js:
                    pairs[(int(ra[j]), int(rb[k]))] += 1
            if pairs or n_olig:
                out.append(dict(korb=b, kora=a, n_atom=sum(pairs.values()),
                                n_res=len(pairs), n_olig=n_olig, pairs=pairs))
    return out


def run(folder, tag, pattern='result_model_*.pdb', limit=None):
    files = sorted(glob.glob(os.path.join(folder, pattern)))
    if limit: files = files[:limit]
    agg = Counter(); rows = []; nmod = 0
    for p in files:
        m = re.search(r'model_(\d+)', os.path.basename(p))
        ifs = interface(p)
        if not ifs:
            continue
        best = max(ifs, key=lambda x: x['n_atom'])
        for pr in best['pairs']:
            agg[pr] += 1
        nmod += 1
        rows.append(dict(arm=tag, model=int(m.group(1)) if m else -1,
                         n_atom=best['n_atom'], n_res=best['n_res'],
                         n_olig=best['n_olig'],
                         n_pairs_all=sum(x['n_atom'] for x in ifs)))
    freq = pd.DataFrame([dict(arm=tag, kora=k[0], korb=k[1], n=v,
                              frac=round(v / nmod, 3)) for k, v in agg.items()])
    return pd.DataFrame(rows), freq.sort_values('n', ascending=False), nmod
