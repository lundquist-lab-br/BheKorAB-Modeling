"""Corrected architecture screen for the KorB4 + KorA4 tetramers.

Two fixes over check_ensemble.py:

1. TOPOLOGY. The old code only examined consecutive chain IDs (A-B, B-C, C-D)
   and called the model canonical if those three matched DS1-DS2-DS1. It never
   looked for additional KorB-KorB interfaces, so collapsed or ring-closed
   assemblies with 5 interfaces were reported as canonical rods. Here every
   pair is examined; the rod is valid only if there are exactly three
   oligomerisation interfaces forming an OPEN path (two chains of degree 1,
   two of degree 2), and the interface sequence is read along that path.

2. AT-HOOK CUTOFF. 4.0 A to a minor-groove acceptor (purine N3 / pyrimidine O2)
   was too strict and missed hooks seated in the groove at 4.0-4.5 A. Both
   counts are reported; hooks45 is used for selection.
"""
import glob, os, re, sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}
BB_PROT = {'N', 'CA', 'C', 'O', 'OXT'}
BB_DNA = {'P', 'OP1', 'OP2', "O3'", "O5'", "C3'", "C4'", "C5'", 'O1P', 'O2P'}

def screen(path):
    ch = []; ri = []; rn = []; an = []; xyz = []; bf = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip()); bf.append(float(l[60:66]))
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
    xyz = np.array(xyz, float); bf = np.array(bf)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
    kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
    dna = [c for c in chains if isd[ch == c].all()]
    T = {c: cKDTree(xyz[ch == c]) for c in chains}
    R = {c: ri[ch == c] for c in chains}
    X = {c: xyz[ch == c] for c in chains}
    o = {}

    # ---- 1. full pairwise KorB interface graph
    links = []
    for i in range(len(korb)):
        for j in range(i + 1, len(korb)):
            a, b = korb[i], korb[j]
            d1 = d2 = 0
            for k, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
                for jj in js:
                    for r in (R[a][k], R[b][jj]):
                        if r <= 24: d1 += 1
                        elif r <= 48: d2 += 1
            if d1 + d2 >= 30:
                links.append((a, b, 'DS1' if d1 > d2 else 'DS2'))
    deg = {}
    for a, b, k in links:
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    ends = [c for c in korb if deg.get(c, 0) == 1]
    o['n_links'] = len(links)
    o['extra_links'] = max(0, len(links) - 3)
    topo = 'invalid'
    path = ''
    if len(links) == 3 and len(ends) == 2 and all(deg.get(c, 0) >= 1 for c in korb):
        cur = ends[0]; seen = [cur]; seq = []
        while True:
            nxt = [(b if a == cur else a, k) for a, b, k in links
                   if cur in (a, b) and (b if a == cur else a) not in seen]
            if not nxt:
                break
            c2, k = nxt[0]
            seq.append(k); seen.append(c2); cur = c2
        if len(seen) == len(korb):
            topo = '-'.join(seq)
            path = '-'.join(seen)
    o['topology'] = topo
    o['chain_path'] = path
    o['rod_valid'] = int(topo == 'DS1-DS2-DS1')

    # ---- 2. AT-hook engagement at two cutoffs
    accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
    ta = cKDTree(xyz[accm]) if accm.any() else None
    d_list = []
    for c in korb:
        g = X[c][np.isin(R[c], [66, 67, 68])]
        d_list.append(float(ta.query(g)[0].min()) if (len(g) and ta is not None) else np.nan)
    d_arr = np.array(d_list, dtype=float)
    o['hooks40'] = int((d_arr < 4.0).sum())
    o['hooks45'] = int((d_arr < 4.5).sum())
    o['hook_dist_max'] = round(float(np.nanmax(d_arr)), 2)

    # ---- 3. KorA dimers seated in the DS1 clefts (by the real path, if valid)
    seated = 0
    if path:
        p = path.split('-')
        ds1_pairs = [(p[0], p[1]), (p[2], p[3])]
    else:
        ds1_pairs = [(a, b) for a, b, k in links if k == 'DS1'][:2]
    for (x, y) in ds1_pairs:
        best = 0
        for i in range(0, len(kora) - 1, 2):
            g, h = kora[i], kora[i + 1]
            n = []
            for b in (x, y):
                cnt = 0
                for a in (g, h):
                    for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                        if 49 <= R[b][k] <= 60:
                            cnt += len(js)
                n.append(cnt)
            best = max(best, min(n))
        seated += int(best >= 5)
    o['clefts_occupied'] = seated

    # ---- 4. clash triage
    pr = np.array(sorted(cKDTree(xyz).query_pairs(2.0)), dtype=int).reshape(-1, 2)
    same = (ch[pr[:, 0]] == ch[pr[:, 1]]) & (np.abs(ri[pr[:, 0]] - ri[pr[:, 1]]) <= 1)
    pr = pr[~same]
    nmotif = nhard = nsoft = 0
    for i, j in pr:
        bi = (an[i] in BB_PROT and not isd[i]) or (an[i] in BB_DNA and isd[i])
        bj = (an[j] in BB_PROT and not isd[j]) or (an[j] in BB_DNA and isd[j])
        mi = (ch[i] in korb and not isd[i] and 66 <= ri[i] <= 68 and an[i] in BB_PROT)
        mj = (ch[j] in korb and not isd[j] and 66 <= ri[j] <= 68 and an[j] in BB_PROT)
        if (mi or mj) and bi and bj: nmotif += 1
        elif bi and bj: nhard += 1
        else: nsoft += 1
    o['n_clash'] = len(pr); o['motif_clash'] = nmotif
    o['hard_clash'] = nhard; o['soft_clash'] = nsoft
    o['worst_A'] = round(float(np.linalg.norm(xyz[pr[:, 0]] - xyz[pr[:, 1]], axis=1).min()), 2) if len(pr) else np.nan

    # ---- 5. DNA straightness and tilt
    if dna:
        d0 = dna[0]
        P = X[d0][an[ch == d0] == 'P']
        o['dna_straight'] = round(float(np.linalg.norm(P[-1] - P[0]) / (3.34 * (len(P) - 1))), 3) if len(P) > 1 else np.nan
        dx = np.vstack([X[c] for c in dna]); c0 = dx.mean(0)
        dax = np.linalg.svd(dx - c0, full_matrices=False)[2][0]
        ang = []
        for c in korb:
            ca = X[c][(R[c] <= 48) & (an[ch == c] == 'CA')]
            if len(ca) >= 10:
                v = np.linalg.svd(ca - ca.mean(0), full_matrices=False)[2][0]
                ang.append(float(np.degrees(np.arccos(abs(float(np.dot(v, dax)))))))
        o['tilt_max'] = round(float(np.max(ang)), 1) if ang else np.nan
    o['plddt'] = round(float(bf[~isd].mean()), 1)
    return o

if __name__ == '__main__':
    ARMS = [('v0_allwedge', 'ens/korab_tet_v0_allwedge_100', 'check_tet_v0_allwedge.csv'),
            ('v1_noKorA', 'ens/korab_tet_v1_noKorA_100', 'check_tet_v1_noKorA.csv'),
            ('v2_oneside', 'ens/korab_tet_v2_oneside_100', 'check_tet_v2_oneside.csv'),
            ('v3_bothsides', 'ens/korab_tet_v3_bothsides_100', 'check_tet_v3_bothsides.csv'),
            ('relaxed_b1', 'ens/korab_tet_relaxed60_b1', 'check_relaxed_b1.csv'),
            ('relaxed_b2', 'ens/korab_tet_relaxed60_b2', 'check_relaxed_b2.csv'),
            ('relaxed_chai', 'ens/korab_tet_relaxed60_chai/pdb', 'check_relaxed_chai.csv')]
    rows = []
    for arm, d, chk in ARMS:
        meta = pd.read_csv(chk).set_index('model')
        for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
            m = int(re.search(r'result_model_(\d+)', p).group(1))
            o = screen(p)
            o['arm'] = arm; o['model'] = m
            if m in meta.index:
                o['confidence'] = float(meta.loc[m].confidence_score)
                o['old_topology'] = meta.loc[m].topology
                o['old_hooks'] = int(meta.loc[m].rgr_engaged)
            rows.append(o)
    df = pd.DataFrame(rows)
    df.to_csv('rod_screen_all.csv', index=False)
    print('models screened: %d' % len(df))
    print('\nhow often did the OLD call "DS1-DS2-DS1" survive the corrected check?')
    old_canon = df[df.old_topology == 'DS1-DS2-DS1']
    print('  old canonical: %d | of those, genuinely open DS1-DS2-DS1 rods: %d (%.0f%%)'
          % (len(old_canon), old_canon.rod_valid.sum(), 100 * old_canon.rod_valid.mean()))
    print('\nper arm, valid open rods:')
    g = df.groupby('arm').agg(n=('model', 'size'), valid_rod=('rod_valid', 'sum'),
                              old_canon=('old_topology', lambda s: (s == 'DS1-DS2-DS1').sum()),
                              med_links=('n_links', 'median'))
    print(g.to_string())
    print('\nhook cutoff effect (valid rods only):')
    v = df[df.rod_valid == 1]
    print('  4 hooks at 4.0 A: %d | at 4.5 A: %d' % ((v.hooks40 == 4).sum(), (v.hooks45 == 4).sum()))
