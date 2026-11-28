"""How close is every tetramer model to v0_allwedge model 56?

All four arms share the same composition (KorB A-D, KorA E-H, DNA I/J), so chains
correspond directly. The DS1-DS2-DS1 rod has a two-fold that maps A<->D, B<->C,
E<->H, F<->G and swaps the DNA strands, so each model is superposed under both
mappings and the better RMSD is kept.

Reported:
  rmsd_prot  CA RMSD over all eight protein chains after Kabsch superposition
  rmsd_korB  CA RMSD over the four KorB chains only (the rod)
  rmsd_dna   P RMSD of the duplex after superposing on protein, i.e. whether the
             DNA sits the same way relative to the same protein scaffold
"""
import glob, re, os
import numpy as np
import pandas as pd

ARMS = [('v0_allwedge', 'ens/korab_tet_v0_allwedge_100', 'check_tet_v0_allwedge.csv'),
        ('v1_noKorA', 'ens/korab_tet_v1_noKorA_100', 'check_tet_v1_noKorA.csv'),
        ('v2_oneside', 'ens/korab_tet_v2_oneside_100', 'check_tet_v2_oneside.csv'),
        ('v3_bothsides', 'ens/korab_tet_v3_bothsides_100', 'check_tet_v3_bothsides.csv')]
KORB = list('ABCD'); KORA = list('EFGH'); DNA = list('IJ')
MAPS = [{c: c for c in KORB + KORA + DNA},
        {'A': 'D', 'B': 'C', 'C': 'B', 'D': 'A',
         'E': 'H', 'F': 'G', 'G': 'F', 'H': 'E', 'I': 'J', 'J': 'I'}]

def load(path):
    """-> dict (chain, resid) -> CA xyz  and  dict (chain, resid) -> P xyz"""
    ca, p = {}, {}
    for l in open(path):
        if not l.startswith('ATOM  '):
            continue
        c, r, a = l[21], int(l[22:26]), l[12:16].strip()
        if a == 'CA':
            ca[(c, r)] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        elif a == 'P':
            p[(c, r)] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    return ca, p

def kabsch_rmsd(P, Q, extraP=None, extraQ=None):
    Pm, Qm = P.mean(0), Q.mean(0)
    Pc, Qc = P - Pm, Q - Qm
    V, S, W = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(V @ W))
    R = V @ np.diag([1, 1, d]) @ W
    Pr = Pc @ R
    rms = float(np.sqrt(((Pr - Qc) ** 2).sum(1).mean()))
    extra = np.nan
    if extraP is not None and len(extraP):
        Er = (extraP - Pm) @ R
        extra = float(np.sqrt(((Er - (extraQ - Qm)) ** 2).sum(1).mean()))
    return rms, R, Pm, Qm, extra

REF = glob.glob('ens/korab_tet_v0_allwedge_100/**/result_model_56.pdb', recursive=True)[0]
rca, rp = load(REF)
print('reference: v0 model 56, %d CA, %d P' % (len(rca), len(rp)))

rows = []
for arm, d, chk in ARMS:
    meta = pd.read_csv(chk).set_index('model')
    for path in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        if arm == 'v0_allwedge' and m == 56:
            continue
        tca, tp = load(path)
        best = None
        for mp in MAPS:
            keys = [k for k in rca if (mp[k[0]], k[1]) in tca]
            kb = [k for k in keys if k[0] in KORB]
            if len(keys) < 200:
                continue
            P = np.array([rca[k] for k in keys])
            Q = np.array([tca[(mp[k[0]], k[1])] for k in keys])
            dk = [k for k in rp if (mp[k[0]], k[1]) in tp]
            EP = np.array([rp[k] for k in dk]) if dk else None
            EQ = np.array([tp[(mp[k[0]], k[1])] for k in dk]) if dk else None
            rms, R, Pm, Qm, dna_rms = kabsch_rmsd(P, Q, EP, EQ)
            Pb = np.array([rca[k] for k in kb])
            Qb = np.array([tca[(mp[k[0]], k[1])] for k in kb])
            rb, *_ = kabsch_rmsd(Pb, Qb)
            if best is None or rms < best[0]:
                best = (rms, rb, dna_rms)
        if best is None:
            continue
        r = meta.loc[m] if m in meta.index else None
        rows.append(dict(arm=arm, model=m, rmsd_prot=round(best[0], 2),
                         rmsd_korB=round(best[1], 2), rmsd_dna=round(best[2], 2),
                         hooks=int(r.rgr_engaged) if r is not None else -1,
                         topology=r.topology if r is not None else '',
                         clefts=int(r.clefts_occupied) if r is not None else -1,
                         straight=r.dna_straight if r is not None else np.nan,
                         clash20=int(r.clash20) if r is not None else -1,
                         conf=round(float(r.confidence_score), 3) if r is not None else np.nan))

df = pd.DataFrame(rows).sort_values('rmsd_prot')
df.to_csv('rmsd_to_model56.csv', index=False)
print('\nprotein CA RMSD to model 56, by arm:')
print(df.groupby('arm').rmsd_prot.describe()[['count', 'min', '25%', '50%', 'max']].round(2).to_string())
for thr in (4, 6, 8):
    s = df[df.rmsd_prot < thr].groupby('arm').size()
    print('  models within %d A: %s' % (thr, s.to_dict()))
print('\nclosest 15 overall:')
print(df.head(15).to_string(index=False))
print('\nclosest 3 per arm:')
print(df.groupby('arm').head(3).sort_values(['arm', 'rmsd_prot']).to_string(index=False))
