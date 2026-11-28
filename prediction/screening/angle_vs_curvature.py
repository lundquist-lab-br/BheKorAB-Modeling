"""Two independent quantities, and whether they correlate.

A. DNA curvature        the straightness ratio already in the check CSVs:
                        chord between the first and last P of strand 1, over
                        3.34 A x (steps). Protein-blind.
B. DS1 / KorA angle     NEW. For each DS1-joined KorB pair and the KorA dimer
                        seated in its cleft: the angle between the principal
                        axis of the KorB pair's oligomerisation domains (CA of
                        residues 1-48, both chains) and the principal axis of
                        the KorA dimer (CA of both chains). Reported as 0-90 deg.
Also recorded: contacts between that KorA dimer and the two KorB linkers, so
angles can be restricted to clefts that are actually occupied.

Then: Spearman correlations between angle, curvature and model confidence.
"""
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

ARMS = [('v0_allwedge', 'ens/korab_tet_v0_allwedge_100', 'check_tet_v0_allwedge.csv'),
        ('v1_noKorA', 'ens/korab_tet_v1_noKorA_100', 'check_tet_v1_noKorA.csv'),
        ('v2_oneside', 'ens/korab_tet_v2_oneside_100', 'check_tet_v2_oneside.csv'),
        ('v3_bothsides', 'ens/korab_tet_v3_bothsides_100', 'check_tet_v3_bothsides.csv')]
PAIRS = [(('A', 'B'), ('E', 'F')), (('C', 'D'), ('G', 'H'))]

def axis(P):
    c = P.mean(0)
    v = np.linalg.svd(P - c, full_matrices=False)[2][0]
    return v / np.linalg.norm(v), c

def ang(u, v):
    c = abs(float(np.dot(u, v)))
    return float(np.degrees(np.arccos(min(1.0, c))))

rows = []
for arm, d, chk in ARMS:
    meta = pd.read_csv(chk).set_index('model')
    for path in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        ch = []; ri = []; an = []; xyz = []
        for l in open(path):
            if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
                ch.append(l[21]); ri.append(int(l[22:26])); an.append(l[12:16].strip())
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        ch = np.array(ch); ri = np.array(ri); an = np.array(an); xyz = np.array(xyz, float)
        r = meta.loc[m] if m in meta.index else None
        T = {c: cKDTree(xyz[ch == c]) for c in set(ch)}
        R = {c: ri[ch == c] for c in set(ch)}
        for (b1, b2), (a1, a2) in PAIRS:
            mb = np.isin(ch, [b1, b2]) & (an == 'CA') & (ri <= 48)
            ma = np.isin(ch, [a1, a2]) & (an == 'CA')
            if mb.sum() < 40 or ma.sum() < 100:
                continue
            ub, cb = axis(xyz[mb])
            ua, ca_ = axis(xyz[ma])
            # contacts between this KorA dimer and the two KorB linkers 49-60
            nlink = 0
            for a in (a1, a2):
                for b in (b1, b2):
                    if a not in T or b not in T:
                        continue
                    for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                        if 49 <= R[b][k] <= 60:
                            nlink += len(js)
            rows.append(dict(arm=arm, model=m, cleft='%s%s/%s%s' % (b1, b2, a1, a2),
                             ds1_kora_angle=round(ang(ub, ua), 1),
                             linker_contacts=nlink,
                             seated=int(nlink >= 10),
                             centroid_sep=round(float(np.linalg.norm(cb - ca_)), 1),
                             dna_straight=float(r.dna_straight) if r is not None else np.nan,
                             confidence=float(r.confidence_score) if r is not None else np.nan,
                             hooks=int(r.rgr_engaged) if r is not None else -1,
                             clefts=int(r.clefts_occupied) if r is not None else -1,
                             tilt_max=float(r.tilt_max) if r is not None else np.nan,
                             plddt=float(r.plddt_prot) if r is not None else np.nan))

df = pd.DataFrame(rows)
df.to_csv('angle_vs_curvature.csv', index=False)
print('cleft observations: %d (seated: %d)' % (len(df), int(df.seated.sum())))
print('\nDS1 / KorA-dimer angle, seated clefts only, by arm:')
s = df[df.seated == 1]
print(s.groupby('arm').ds1_kora_angle.describe()[['count', 'mean', '50%', 'std', 'min', 'max']].round(1).to_string())

def corr(frame, label):
    if len(frame) < 10:
        return
    out = []
    for a, b in [('ds1_kora_angle', 'dna_straight'), ('ds1_kora_angle', 'confidence'),
                 ('dna_straight', 'confidence'), ('ds1_kora_angle', 'tilt_max'),
                 ('dna_straight', 'plddt')]:
        rho, p = spearmanr(frame[a], frame[b])
        out.append('%s~%s rho=%+.3f p=%.2g' % (a, b, rho, p))
    print('  %-26s n=%3d  %s' % (label, len(frame), ' | '.join(out)))

print('\nSpearman correlations (seated clefts):')
corr(s, 'all arms pooled')
for arm in s.arm.unique():
    corr(s[s.arm == arm], arm)

print('\nis there an optimum? confidence binned by angle (seated clefts, all arms):')
b = s.copy()
b['bin'] = pd.cut(b.ds1_kora_angle, [0, 15, 30, 45, 60, 75, 90])
print(b.groupby('bin', observed=True).agg(n=('confidence', 'size'), conf=('confidence', 'median'),
                                          straight=('dna_straight', 'median'),
                                          hooks=('hooks', 'mean')).round(3).to_string())
print('\nconfidence binned by DNA straightness:')
b['sbin'] = pd.cut(b.dna_straight, [0, 0.7, 0.78, 0.84, 0.90, 1.0])
print(b.groupby('sbin', observed=True).agg(n=('confidence', 'size'), conf=('confidence', 'median'),
                                           angle=('ds1_kora_angle', 'median'),
                                           hooks=('hooks', 'mean')).round(3).to_string())
