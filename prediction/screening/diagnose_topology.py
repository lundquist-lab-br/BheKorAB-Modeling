"""Audit the topology and AT-hook calls on named models.

check_ensemble.py assumed the KorB chains sit along the rod in chain-ID order
(A-B, B-C, C-D). This prints the FULL pairwise interface matrix instead, so the
real connectivity is visible, and lists per-chain RGR distances to the minor
groove with several cutoffs.
"""
import glob, sys
import numpy as np
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}

def load(path):
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return (np.array(ch), np.array(ri), np.array(rn), np.array(an), np.array(xyz, float))

def report(path, label):
    ch, ri, rn, an, xyz = load(path)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
    T = {c: cKDTree(xyz[ch == c]) for c in chains}
    R = {c: ri[ch == c] for c in chains}
    X = {c: xyz[ch == c] for c in chains}
    print('=== %s' % label)
    print('    KorB chains: %s' % korb)
    print('    pairwise KorB interfaces (contacts <4.5 A, split by domain):')
    links = []
    for i in range(len(korb)):
        for j in range(i + 1, len(korb)):
            a, b = korb[i], korb[j]
            d1 = d2 = dbd = 0
            for k, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
                for jj in js:
                    for r in (R[a][k], R[b][jj]):
                        if r <= 24: d1 += 1
                        elif r <= 48: d2 += 1
                        else: dbd += 1
            if d1 + d2 + dbd == 0:
                continue
            kind = '-'
            if d1 + d2 >= 30:
                kind = 'DS1' if d1 > d2 else 'DS2'
            print('      %s-%s  DS1-half %4d  DS2-half %4d  DBD %4d  -> %s' % (a, b, d1, d2, dbd, kind))
            if kind != '-':
                links.append((a, b, kind))
    # walk the rod from the chain with only one oligomerisation partner
    deg = {}
    for a, b, k in links:
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    ends = [c for c in korb if deg.get(c, 0) == 1]
    order = None
    if len(links) == 3 and len(ends) == 2:
        cur = ends[0]; seen = [cur]; seq = []
        while True:
            nxt = [(b if a == cur else a, k) for a, b, k in links if cur in (a, b)
                   and (b if a == cur else a) not in seen]
            if not nxt:
                break
            c2, k = nxt[0]
            seq.append(k); seen.append(c2); cur = c2
        order = '-'.join(seq) + '   (chain path %s)' % '-'.join(seen)
    print('    ACTUAL rod topology: %s' % (order if order else 'not a simple 4-chain chain: %d links, ends %s' % (len(links), ends)))

    # AT-hook engagement, per chain, several cutoffs
    dna = [c for c in chains if isd[ch == c].all()]
    accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
    ta = cKDTree(xyz[accm])
    tall = cKDTree(xyz[np.isin(ch, dna)])
    print('    AT-hook (66-68) distances:')
    n40 = n45 = n50 = 0
    for c in korb:
        g = X[c][np.isin(R[c], [66, 67, 68])]
        if not len(g):
            continue
        dmin = float(ta.query(g)[0].min())
        dany = float(tall.query(g)[0].min())
        # per-residue, Arg68 specifically
        d68 = float(ta.query(X[c][R[c] == 68])[0].min()) if (R[c] == 68).any() else np.nan
        n40 += dmin < 4.0; n45 += dmin < 4.5; n50 += dmin < 5.0
        print('      chain %s  min to groove acceptor %5.2f A | Arg68 %5.2f A | nearest DNA atom %5.2f A  %s'
              % (c, dmin, d68, dany, 'ENGAGED' if dmin < 4.0 else ''))
    print('    engaged at 4.0/4.5/5.0 A: %d / %d / %d' % (n40, n45, n50))
    print()

for spec in sys.argv[1:]:
    label, pat = spec.split('=', 1)
    hits = glob.glob(pat, recursive=True)
    if not hits:
        print('NOT FOUND:', pat)
        continue
    report(hits[0], label)
