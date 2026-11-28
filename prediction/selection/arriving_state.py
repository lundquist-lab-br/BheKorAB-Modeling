"""Stage the candidate ARRIVING state: a DS2-joined KorB dimer held by a KorA
dimer that is already reading the major groove, with the KorB DNA-binding
domains still off the DNA.

Selection (from ds2_unit_test.csv, KorAx2_KorBx2 + DNA ensembles):
  KorB-KorB interface is DS2
  one KorA dimer contacts both KorB protomers
  KorA reading face makes >= 6 major-groove base contacts
  neither AT-hook is within 4.5 A of a minor-groove acceptor

Then measured per model: how far each KorB DBD and AT-hook sits from the duplex,
the KorA-KorB and KorA-KorA interface sizes, and clash content, so the state can
be judged as a real docked intermediate rather than a KorB that simply fell off.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re, shutil
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = KORAB_DATA + "/KorA/Boltz2"
NUC = ['DA', 'DG', 'DT', 'DC']
OUT = 'arriving_state'
os.makedirs(OUT, exist_ok=True)

d = pd.read_csv('ds2_unit_test.csv')
w = d[~d.dataset.str.contains('no_DNA')]
sel = w[(w.iface == 'DS2') & (w.grip_both == 1) & (w.korA_major >= 6) & (w.hooks_engaged == 0)]
print('candidates: %d' % len(sel))

rows = []
for _, r in sel.iterrows():
    hits = glob.glob(os.path.join(ROOT, r.dataset, '**', 'result_model_%d*.pdb' % int(r.model)),
                     recursive=True)
    hits = [h for h in hits if re.search(r'result_model_%d[_.]' % int(r.model), os.path.basename(h))]
    if not hits:
        continue
    path = hits[0]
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
    if len(korb) < 2 or len(kora) < 2 or not dna:
        continue
    td = cKDTree(xyz[np.isin(ch, dna)])
    T = {c: cKDTree(xyz[ch == c]) for c in chains}
    R = {c: ri[ch == c] for c in chains}
    X = {c: xyz[ch == c] for c in chains}
    dbd = [float(td.query(X[c][R[c] >= 61])[0].min()) for c in korb]
    hook = [float(td.query(X[c][np.isin(R[c], [66, 67, 68])])[0].min()) for c in korb]
    koraB = sum(sum(len(js) for js in T[b].query_ball_tree(T[a], 4.5)) for b in korb for a in kora)
    koraA = sum(len(js) for js in T[kora[0]].query_ball_tree(T[kora[1]], 4.5))
    korbB = sum(len(js) for js in T[korb[0]].query_ball_tree(T[korb[1]], 4.5))
    pr = np.array(sorted(cKDTree(xyz).query_pairs(2.0)), dtype=int).reshape(-1, 2)
    same = (ch[pr[:, 0]] == ch[pr[:, 1]]) & (np.abs(ri[pr[:, 0]] - ri[pr[:, 1]]) <= 1)
    pr = pr[~same]
    rows.append(dict(dataset=r.dataset, model=int(r.model), path=path,
                     dbd_to_dna_min=round(min(dbd), 1), dbd_to_dna_max=round(max(dbd), 1),
                     hook_to_dna_min=round(min(hook), 1), hook_to_dna_max=round(max(hook), 1),
                     hook_axis_deg=r.hook_axis_deg, korA_major=int(r.korA_major),
                     korA_korB_contacts=koraB, korA_korA_contacts=koraA,
                     korB_korB_contacts=korbB, n_clash=len(pr),
                     worst_A=round(float(np.linalg.norm(xyz[pr[:, 0]] - xyz[pr[:, 1]], axis=1).min()), 2) if len(pr) else np.nan,
                     plddt=round(float(bf[~isd].mean()), 1)))

df = pd.DataFrame(rows)
print('\nmeasured %d' % len(df))
print('KorB DBD distance to DNA: median min %.1f A, median max %.1f A'
      % (df.dbd_to_dna_min.median(), df.dbd_to_dna_max.median()))
print('AT-hook distance to DNA : median min %.1f A, median max %.1f A'
      % (df.hook_to_dna_min.median(), df.hook_to_dna_max.median()))
print('KorA-KorB interface: median %d contacts | KorA-KorA %d | KorB-KorB(DS2) %d'
      % (df.korA_korB_contacts.median(), df.korA_korA_contacts.median(), df.korB_korB_contacts.median()))

# a genuine docked intermediate: KorB clearly off the DNA but firmly held by KorA
best = df[(df.dbd_to_dna_min >= 5) & (df.korA_korB_contacts >= 100) & (df.n_clash <= 3)]
best = best.sort_values(['n_clash', 'korA_korB_contacts'], ascending=[True, False])
print('\nclean intermediates (DBD >=5 A off DNA, KorA-KorB >=100 contacts, <=3 clashes): %d' % len(best))
for _, r in best.iterrows():
    tag = '20bp' if '20bp' in r.dataset else '40bp'
    name = ('arriving_%s_model%03d_dbd%04.1fA_korAB%03d_clash%d.pdb'
            % (tag, int(r.model), r.dbd_to_dna_min, int(r.korA_korB_contacts), int(r.n_clash)))
    shutil.copy(r.path, os.path.join(OUT, name))
    rows[0] = rows[0]
best = best.assign(filename=['arriving_%s_model%03d_dbd%04.1fA_korAB%03d_clash%d.pdb'
                             % ('20bp' if '20bp' in r.dataset else '40bp', int(r.model),
                                r.dbd_to_dna_min, int(r.korA_korB_contacts), int(r.n_clash))
                             for _, r in best.iterrows()])
best.drop(columns=['path']).to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
df.drop(columns=['path']).to_csv('arriving_candidates.csv', index=False)
print(best[['filename', 'dbd_to_dna_min', 'hook_to_dna_min', 'hook_axis_deg', 'korA_major',
            'korA_korB_contacts', 'korB_korB_contacts', 'n_clash', 'worst_A', 'plddt']].to_string(index=False))
