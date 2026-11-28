"""AlphaFold 3 cross-check of the KorB oligomerisation interfaces: which chain
pairs form DS1 or DS2 in each AF3 model. Writes af3_korb_iface.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import os, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree

A = KORAB_DATA + "/KorA/AF3/folds_23nov"
NUC = {'DA', 'DT', 'DG', 'DC'}

def read(p):
    ch = []; ri = []; rn = []; xyz = []
    for l in open(p):
        if l.startswith('ATOM'):
            f = l.split()
            if f[2] == 'H': continue
            ch.append(f[6]); ri.append(int(f[8])); rn.append(f[5])
            xyz.append((float(f[10]), float(f[11]), float(f[12])))
    return np.array(ch), np.array(ri), np.array(rn), np.array(xyz, float)

JOBS = ['bhe_korb_dimer', 'bhe_korb_dimer_without_dna', 'bhe_korb_dimer_with_dna',
        'bhe_korb_dimer_with_dna_from_suerat_2003', 'bhe_korb_tetramer_full_protein',
        'bhe_korb_tetramer_with_dna_from_seubert_2003', 'bhe_korb_oligo_domain_1_49_tetramer',
        'bhe_korb_oligo_domain_residues_1_49', 'bhe_korab_dimer',
        'bhe_korab_dimer_with_seubert_2003_dna_20bp', 'bhe_korab_dimer_with_seubert_2003_dna_40bp']

rows = []
for job in JOBS:
    for p in sorted(glob.glob(f'{A}/{job}/*model_*.cif')):
        ch, ri, rn, xyz = read(p)
        isd = np.isin(rn, list(NUC))
        chains = list(dict.fromkeys(ch))
        korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() in (89, 49)]
        if len(korb) < 2: continue
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        ifc = []
        for i in range(len(korb)):
            for j in range(i + 1, len(korb)):
                a, b = korb[i], korb[j]; d1 = d2 = 0
                for k, js in enumerate(T[a].query_ball_tree(T[b], 4.5)):
                    for l in js:
                        for rr in (R[a][k], R[b][l]):
                            if rr <= 24: d1 += 1
                            elif rr <= 48: d2 += 1
                if d1 + d2 >= 30: ifc.append('DS1' if d1 > d2 else 'DS2')
        rows.append({'job': job, 'model': os.path.basename(p), 'n_korb': len(korb),
                     'ifaces': ';'.join(ifc) if ifc else 'none', 'n_DS1': ifc.count('DS1'), 'n_DS2': ifc.count('DS2')})

df = pd.DataFrame(rows)
df.to_csv('af3_korb_iface.csv', index=False)
g = df.groupby('job').agg(n=('model', 'size'), korb=('n_korb', 'first'),
                          DS1=('n_DS1', 'sum'), DS2=('n_DS2', 'sum'),
                          models_with_DS1=('n_DS1', lambda x: (x > 0).sum()))
print(g.to_string())
print('\n--- propping test within AF3 models that HAVE a DS1 interface ---')
c = pd.read_csv('af3_cleft.csv')
d = c[(c.has_DS1 == 1) & (c.DS1_core_to_DNA_min.notna())]
for s, gg in d.groupby('cleft_seated'):
    print('  KorA seated in the DS1 cleft = %d (n=%d): DS1 core to DNA median %.1f A, range %.1f-%.1f' % (
        s, len(gg), gg.DS1_core_to_DNA_min.median(), gg.DS1_core_to_DNA_min.min(), gg.DS1_core_to_DNA_min.max()))
print('\n  AF3 models with a DS1 interface: %d; of those KorA seated in the cleft: %d' % (
    (c.has_DS1 == 1).sum(), ((c.has_DS1 == 1) & (c.cleft_seated == 1)).sum()))
print('  AF3 models without any DS1 interface: %d (cleft impossible by definition)' % ((c.has_DS1 == 0).sum()))