"""Pairing classification and groove readout for the straddle arms, same code paths."""
import os, sys; sys.path.append(os.getcwd())
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from groove_fn import groove

NUC = ['DA', 'DG', 'DT', 'DC']
DIRS = {'straddle_b1': 'ens/korab_tet_straddle60_b1',
        'straddle_b2': 'ens/korab_tet_straddle60_b2'}

rod = pd.read_csv('rod_screen_straddle.csv')
paths = {(r.arm, r.model): r.chain_path for _, r in rod.iterrows()
         if isinstance(r.chain_path, str) and r.chain_path}

pair_rows, groove_rows = [], []
for arm, d in DIRS.items():
    for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', p).group(1))
        o = groove(p); o['arm'] = arm; o['model'] = m
        groove_rows.append(o)

        path = paths.get((arm, m))
        if not path:
            continue
        pp = path.split('-')
        if len(pp) != 4:
            continue
        ds1a, ds1b = {pp[0], pp[1]}, {pp[2], pp[3]}
        ch = []; ri = []; rn = []; xyz = []
        for l in open(p):
            if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
                ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); xyz = np.array(xyz, float)
        isd = np.isin(rn, NUC)
        chains = list(dict.fromkeys(ch))
        korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
        kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}

        def best_partner(a):
            scores = {}
            for b in korb:
                link = tot = 0
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    tot += len(js)
                    if 49 <= R[b][k] <= 60:
                        link += len(js)
                scores[b] = (link, tot)
            bl = max(scores, key=lambda b: (scores[b][0], scores[b][1]))
            return (bl if scores[bl][0] + scores[bl][1] >= 5 else None,
                    scores[bl][0], scores[bl][1])

        for i in range(0, len(kora) - 1, 2):
            a1, a2 = kora[i], kora[i + 1]
            p1, l1, t1 = best_partner(a1)
            p2, l2, t2 = best_partner(a2)
            if p1 is None and p2 is None:
                cls = 'none'
            elif p1 is None or p2 is None:
                cls = 'one-sided'
            elif ({p1, p2} <= ds1a) or ({p1, p2} <= ds1b):
                cls = 'cis' if p1 != p2 else 'cis-same-chain'
            else:
                cls = 'straddle'
            pair_rows.append(dict(arm=arm, model=m, dimer='%s%s' % (a1, a2),
                                  partner1=p1, partner2=p2, cls=cls,
                                  link1=l1, link2=l2, path=path))

pd.DataFrame(pair_rows).to_csv('kora_pairing_straddle.csv', index=False)
pd.DataFrame(groove_rows).to_csv('kora_groove_straddle.csv', index=False)
print('dimers classified:', len(pair_rows), '| models grooved:', len(groove_rows))
print(pd.crosstab(pd.DataFrame(pair_rows).arm, pd.DataFrame(pair_rows).cls).to_string())
