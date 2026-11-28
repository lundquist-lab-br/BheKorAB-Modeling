"""Classify the KorB4 assembly topology properly, instead of pass/fail.

Possible architectures for four protomers using two distinct surfaces:
  open rod      3 interfaces forming a path. Alternating = DS1-DS2-DS1.
  closed ring   4 interfaces forming a cycle. Alternating = DS1-DS2-DS1-DS2,
                i.e. every protomer uses BOTH its surfaces and no end is left
                unsatisfied. This is a legitimate oligomer, not a failure.
  other         branched, or a ring/rod plus extra contacts

Weak contacts are reported separately: an interface carrying far fewer contacts
than the others is likely incidental packing rather than a real interface, so
the classification is repeated after dropping interfaces below a threshold.
"""
import glob, os, re, sys, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}

def interfaces(path, min_contacts=30):
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
    xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
    dna = [c for c in chains if isd[ch == c].all()]
    T = {c: cKDTree(xyz[ch == c]) for c in chains}
    R = {c: ri[ch == c] for c in chains}
    X = {c: xyz[ch == c] for c in chains}
    links = []
    for a, b in itertools.combinations(korb, 2):
        d1 = d2 = 0
        for k, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
            for jj in js:
                for r in (R[a][k], R[b][jj]):
                    if r <= 24: d1 += 1
                    elif r <= 48: d2 += 1
        if d1 + d2 >= min_contacts:
            links.append(dict(a=a, b=b, kind='DS1' if d1 > d2 else 'DS2', n=d1 + d2))
    # hooks
    accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
    ta = cKDTree(xyz[accm]) if accm.any() else None
    hooks = 0
    if ta is not None:
        for c in korb:
            g = X[c][np.isin(R[c], [66, 67, 68])]
            if len(g) and float(ta.query(g)[0].min()) < 4.5:
                hooks += 1
    return korb, links, hooks

def classify(korb, links):
    deg = {c: 0 for c in korb}
    for L in links:
        deg[L['a']] += 1; deg[L['b']] += 1
    n = len(links)
    kinds = [L['kind'] for L in links]
    nds1 = kinds.count('DS1'); nds2 = kinds.count('DS2')
    if n == 3 and sorted(deg.values()) == [1, 1, 2, 2]:
        # walk the path
        ends = [c for c in korb if deg[c] == 1]
        cur = ends[0]; seen = [cur]; seq = []
        while True:
            nxt = [(L['b'] if L['a'] == cur else L['a'], L['kind']) for L in links
                   if cur in (L['a'], L['b']) and (L['b'] if L['a'] == cur else L['a']) not in seen]
            if not nxt: break
            c2, k = nxt[0]; seq.append(k); seen.append(c2); cur = c2
        s = '-'.join(seq)
        return ('open rod ' + s, s == 'DS1-DS2-DS1')
    if n == 4 and all(d == 2 for d in deg.values()):
        # walk the cycle
        cur = korb[0]; prev = None; seq = []; seen = [cur]
        for _ in range(4):
            nxt = [(L['b'] if L['a'] == cur else L['a'], L['kind']) for L in links
                   if cur in (L['a'], L['b']) and (L['b'] if L['a'] == cur else L['a']) != prev]
            if not nxt: break
            c2, k = nxt[0]; seq.append(k); prev = cur; cur = c2
        alt = len(seq) == 4 and seq[0] != seq[1] and seq[1] != seq[2] and seq[2] != seq[3] and seq[3] != seq[0]
        return ('closed ring ' + '-'.join(seq), alt)
    return ('other (%d links, DS1 %d / DS2 %d)' % (n, nds1, nds2), False)

if __name__ == '__main__':
    DIRS = {'v0_allwedge': 'ens/korab_tet_v0_allwedge_100',
            'v1_noKorA': 'ens/korab_tet_v1_noKorA_100',
            'v2_oneside': 'ens/korab_tet_v2_oneside_100',
            'v3_bothsides': 'ens/korab_tet_v3_bothsides_100',
            'relaxed_b1': 'ens/korab_tet_relaxed60_b1',
            'relaxed_b2': 'ens/korab_tet_relaxed60_b2',
            'relaxed_chai': 'ens/korab_tet_relaxed60_chai/pdb'}
    rows = []
    for arm, d in DIRS.items():
        for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
            m = int(re.search(r'result_model_(\d+)', p).group(1))
            korb, links, hooks = interfaces(p)
            cls, alt = classify(korb, links)
            # repeat after dropping weak interfaces (< 35% of the median)
            if links:
                med = np.median([L['n'] for L in links])
                strong = [L for L in links if L['n'] >= 0.35 * med]
            else:
                strong = []
            cls2, alt2 = classify(korb, strong)
            rows.append(dict(arm=arm, model=m, n_links=len(links), n_strong=len(strong),
                             arch_all=cls, arch_strong=cls2, alternating=int(alt2),
                             hooks45=hooks,
                             link_sizes=','.join(str(L['n']) for L in sorted(links, key=lambda x: -x['n']))))
    df = pd.DataFrame(rows)
    df.to_csv('architecture_classes.csv', index=False)
    df['family'] = df.arch_strong.str.split(' ').str[:2].str.join(' ')
    print('architecture census (after dropping weak interfaces):')
    print(df.family.value_counts().to_string())
    print('\nby arm:')
    print(pd.crosstab(df.arm, df.family).to_string())
    print('\nhooks engaged (4.5 A) by family:')
    print(df.groupby('family').hooks45.agg(['size', 'mean', 'median']).round(2).to_string())
    print('\nalternating closed rings with all four hooks engaged:')
    sel = df[(df.family == 'closed ring') & (df.alternating == 1) & (df.hooks45 == 4)]
    print('  %d models' % len(sel))
    print(sel.groupby('arm').size().to_string() if len(sel) else '')
