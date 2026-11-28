"""Compare the relaxed 9-restraint/60 bp arms (b1, b2 Boltz; Chai) against the
v0 all-wedge baseline, and run clash triage on each to count model-56-like hits.
"""
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

# attach Chai's aggregate_score as the confidence column
cm = pd.read_csv('ens/korab_tet_relaxed60_chai/metrics.csv')
cm['model'] = cm.filename.str.extract(r'model_idx_(\d+)').astype(int)
cm = cm.rename(columns={'aggregate_score': 'confidence_score'})[['model', 'confidence_score', 'iptm', 'ptm']]
ch = pd.read_csv('check_relaxed_chai.csv')
if 'confidence_score' in ch.columns:
    ch = ch.drop(columns=[c for c in ['confidence_score', 'iptm', 'ptm'] if c in ch.columns])
ch = ch.merge(cm, on='model', how='left')
ch.to_csv('check_relaxed_chai.csv', index=False)

ARMS = [('v0 baseline (29r,80bp)', 'check_tet_v0_allwedge.csv', 'ens/korab_tet_v0_allwedge_100'),
        ('relaxed b1 (9r,60bp)', 'check_relaxed_b1.csv', 'ens/korab_tet_relaxed60_b1'),
        ('relaxed b2 (9r,60bp)', 'check_relaxed_b2.csv', 'ens/korab_tet_relaxed60_b2'),
        ('relaxed Chai (9r,60bp)', 'check_relaxed_chai.csv', 'ens/korab_tet_relaxed60_chai/pdb')]
NUC = ['DA', 'DG', 'DT', 'DC']
BB_PROT = {'N', 'CA', 'C', 'O', 'OXT'}
BB_DNA = {'P', 'OP1', 'OP2', "O3'", "O5'", "C3'", "C4'", "C5'", 'O1P', 'O2P'}

def triage(path):
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an); xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    t = cKDTree(xyz)
    pr = np.array(sorted(t.query_pairs(2.0)), dtype=int).reshape(-1, 2)
    same = (ch[pr[:, 0]] == ch[pr[:, 1]]) & (np.abs(ri[pr[:, 0]] - ri[pr[:, 1]]) <= 1)
    pr = pr[~same]
    nmotif = nhard = 0
    for i, j in pr:
        bi = (an[i] in BB_PROT and not isd[i]) or (an[i] in BB_DNA and isd[i])
        bj = (an[j] in BB_PROT and not isd[j]) or (an[j] in BB_DNA and isd[j])
        mi = (ch[i] in 'ABCD' and not isd[i] and 66 <= ri[i] <= 68 and an[i] in BB_PROT)
        mj = (ch[j] in 'ABCD' and not isd[j] and 66 <= ri[j] <= 68 and an[j] in BB_PROT)
        if (mi or mj) and bi and bj: nmotif += 1
        elif bi and bj: nhard += 1
    return len(pr), nmotif, nhard

rows = []
for nm, f, d in ARMS:
    x = pd.read_csv(f)
    n = len(x); nb = 4
    four = x[x.rgr_engaged == 4]
    # triage every four-hook model
    usable = 0
    for m in four.model.astype(int):
        p = glob.glob('%s/**/result_model_%d.pdb' % (d, m), recursive=True)
        if not p: continue
        nc, nmo, nh = triage(p[0])
        if nmo == 0 and nh == 0: usable += 1
    rows.append(dict(arm=nm, n=n, canon=(x.topology == 'DS1-DS2-DS1').sum(),
                     both_clefts=(x.clefts_occupied == 2).sum(),
                     hooks_pct=round(100 * x.rgr_engaged.sum() / (nb * n), 1),
                     four_hook=len(four), four_hook_usable=usable,
                     med_straight=round(x.dna_straight.median(), 3),
                     med_tilt=round(x.tilt_max.median(), 1),
                     med_clash=int(x.clash20.median()),
                     best_conf=round(x.confidence_score.max(), 3) if x.confidence_score.notna().any() else np.nan))
df = pd.DataFrame(rows)
df.to_csv('relaxed_comparison.csv', index=False)
print(df.to_string(index=False))
