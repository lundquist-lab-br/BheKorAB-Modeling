"""Which KorA-KorB(DBD) contacts are observed AND compatible with the AT-hook in the
minor groove? DNA-containing unconstrained ensembles only.

For every (model, KorB chain, KorA chain) where KorA touches the DBD (61-89):
  - is that chain's RGR (66-68) within 4 A of a minor-groove acceptor (N3/O2)?
  - does the SAME KorA chain also touch the linker (49-60)?
Then per residue pair: occupancy, and the fraction of its occurrences in which the
hook is in the groove. A good restraint is frequent AND groove-compatible.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, collections
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
DIRS = ['KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files',
        'KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files',
        'KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files']
NUC = ['DA', 'DG', 'DT', 'DC']
ACC = {('DA', 'N3'), ('DG', 'N3'), ('DT', 'O2'), ('DC', 'O2')}

tot = collections.Counter(); groove = collections.Counter()
inst = []
nchain = 0
for d in DIRS:
    for path in sorted(glob.glob(os.path.join(ROOT, d, '**', 'result_model_*.pdb'), recursive=True)):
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
        kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
        dna = [c for c in chains if isd[ch == c].all()]
        if not korb or not kora or not dna:
            continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        X = {c: xyz[ch == c] for c in chains}
        accm = np.array([(r, a2) in ACC for r, a2 in zip(rn, an)]) & np.isin(ch, dna)
        ta = cKDTree(xyz[accm]) if accm.any() else None
        m = int(re.search(r'result_model_(\d+)', path).group(1))
        for b in korb:
            rgr = X[b][np.isin(R[b], [66, 67, 68])]
            if not len(rgr) or ta is None:
                continue
            nchain += 1
            ing = int(ta.query(rgr)[0].min() < 4.0)
            for a in kora:
                dbd_hits = []; lnk = 0
                for k, js in enumerate(T[b].query_ball_tree(T[a], 4.5)):
                    rb = R[b][k]
                    if rb >= 61:
                        for j in js:
                            dbd_hits.append((rb, int(R[a][j])))
                    elif 49 <= rb <= 60:
                        lnk += len(js)
                if len(dbd_hits) < 5:
                    continue
                for p in set(dbd_hits):
                    tot[p] += 1
                    if ing:
                        groove[p] += 1
                inst.append(dict(dataset=d, model=m, korb=b, kora=a,
                                 n_dbd=len(dbd_hits), n_linker=lnk,
                                 rgr_in_groove=ing))

idf = pd.DataFrame(inst)
idf.to_csv('dbd_kora_instances_dna.csv', index=False)
rows = []
for p, n in tot.items():
    rows.append(dict(korb_resid=p[0], kora_resid=p[1], n_models=n,
                     frac_of_chains=round(n / nchain, 4),
                     groove_frac=round(groove[p] / n, 3)))
pdf = pd.DataFrame(rows).sort_values('n_models', ascending=False)
pdf.to_csv('dbd_kora_pairs_dna.csv', index=False)
print('KorB chains with DNA scanned: %d | DBD-KorA instances: %d' % (nchain, len(idf)))
print('\noverall RGR in minor groove: all chains %.1f%% | chains whose DBD is held by KorA %.1f%%'
      % (100 * idf.rgr_in_groove.mean() if len(idf) else float('nan'),
         100 * idf.rgr_in_groove.mean()))
print('\nco-occurrence with the LINKER interface we restrained:')
print('   DBD contact AND linker contact, same KorA chain: %d of %d instances (%.0f%%)'
      % ((idf.n_linker > 0).sum(), len(idf), 100 * (idf.n_linker > 0).mean()))
print('   RGR in groove when linker also contacted: %.1f%%' % (100 * idf[idf.n_linker > 0].rgr_in_groove.mean()))
print('   RGR in groove when DBD contact only     : %.1f%%' % (100 * idf[idf.n_linker == 0].rgr_in_groove.mean()))
print('\ntop 25 DBD-KorA pairs by occupancy (groove_frac = fraction with the hook in the groove):')
print(pdf.head(25).to_string(index=False))
print('\nbest restraint candidates: n_models >= 100 and groove_frac >= 0.70')
print(pdf[(pdf.n_models >= 100) & (pdf.groove_frac >= 0.70)].head(20).to_string(index=False))
