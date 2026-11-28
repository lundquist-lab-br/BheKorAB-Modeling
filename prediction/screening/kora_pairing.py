"""How does a KorA dimer sit on the KorB rod: within one DS1 pair, or straddling?

The rod is DS1-DS2-DS1, so along the chain path p0-p1-p2-p3 the DS1 pairs are
(p0,p1) and (p2,p3) and the central DS2 interface is (p1,p2).

For each KorA dimer, record which KorB chain each protomer contacts most (by
contacts to the linker 49-60, falling back to all contacts), then classify:

  cis        both protomers sit on the SAME DS1 pair   (e.g. E on p0, F on p1)
  straddle   the protomers sit on chains from DIFFERENT DS1 pairs, i.e. the
             dimer spans the central DS2 interface     (e.g. E on p1, F on p2)
  one-sided  only one protomer contacts the rod
  none       neither does

The restraint set written for these runs is cis (E-A, F-B and G-C, H-D with
dimers E-F and G-H). This measures what the models do when NOT told.
"""
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
DIRS = {'v1_noKorA': 'ens/korab_tet_v1_noKorA_100',
        'v2_oneside': 'ens/korab_tet_v2_oneside_100',
        'v0_allwedge': 'ens/korab_tet_v0_allwedge_100',
        'relaxed_b1': 'ens/korab_tet_relaxed60_b1',
        'relaxed_b2': 'ens/korab_tet_relaxed60_b2'}

rod = pd.read_csv('rod_screen_all.csv')
paths = {(r.arm, r.model): r.chain_path for _, r in rod.iterrows() if isinstance(r.chain_path, str) and r.chain_path}

rows = []
for arm, d in DIRS.items():
    for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', p).group(1))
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
            # prefer linker contacts, fall back to total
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
            rows.append(dict(arm=arm, model=m, dimer='%s%s' % (a1, a2),
                             partner1=p1, partner2=p2, cls=cls,
                             link1=l1, link2=l2, path=path))

df = pd.DataFrame(rows)
df.to_csv('kora_pairing.csv', index=False)
print('KorA dimers analysed: %d' % len(df))
print('\nclassification by arm (row %):')
ct = pd.crosstab(df.arm, df.cls, normalize='index').round(3) * 100
print(ct.to_string())
print('\ncounts:')
print(pd.crosstab(df.arm, df.cls).to_string())
print('\nUNRESTRAINED ARM ONLY (v1_noKorA), dimers that touch the rod at all:')
v = df[(df.arm == 'v1_noKorA') & (df.cls.isin(['cis', 'straddle', 'cis-same-chain']))]
print(v.cls.value_counts().to_string())
print('\nsame, restricted to dimers with real linker contact on both protomers:')
v2 = v[(v.link1 >= 5) & (v.link2 >= 5)]
print(v2.cls.value_counts().to_string())
