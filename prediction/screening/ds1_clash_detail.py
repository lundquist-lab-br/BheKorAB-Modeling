"""Composition of the KorA/DNA overlap in composite_ds1_dna.pdb, compared with
the DS2 arriving composite.  A side-chain overlap is relaxable by restrained
minimisation; a backbone-into-backbone overlap is not."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

BB = {'N', 'CA', 'C', 'O', 'OXT'}
def load(p):
    out = []
    for l in open(p):
        if l.startswith('ATOM  '):
            out.append(dict(ch=l[21], ri=int(l[22:26]), rn=l[17:20].strip(), an=l[12:16].strip(),
                            xyz=(float(l[30:38]), float(l[38:46]), float(l[46:54]))))
    return pd.DataFrame(out)

rows = []
for tag, path in (('DS1_on_DNA', 'composite_ds1_dna.pdb'), ('DS2_arriving', 'composite_arriving.pdb')):
    d = load(path)
    d = d[~d.an.str.startswith('H')]
    kora = d[d.ch.isin(['C', 'D'])]
    dna = d[d.ch.isin(['E', 'F'])]
    t = cKDTree(np.array(list(dna.xyz)))
    q, idx = t.query(np.array(list(kora.xyz)))
    for (_, a), dist, j in zip(kora.iterrows(), q, idx):
        if dist < 2.5:
            b = dna.iloc[j]
            rows.append(dict(system=tag, dist=round(float(dist), 2),
                             kora='%s %s%d %s' % (a.ch, a.rn, a.ri, a.an),
                             kora_part='backbone' if a.an in BB else 'side chain',
                             dna='%s %s%d %s' % (b.ch, b.rn, b.ri, b.an),
                             dna_part='backbone' if b.an in ("P","OP1","OP2","O5'","C5'","C4'","C3'","O3'") else 'base/sugar'))
r = pd.DataFrame(rows).sort_values(['system', 'dist'])
r.to_csv('ds1_clash_detail.csv', index=False)
for s, g in r.groupby('system'):
    hard = g[(g.dist < 2.0) & (g.kora_part == 'backbone') & (g.dna_part == 'backbone')]
    print('\n%s: %d contacts <2.5 A, %d <2.0 A' % (s, len(g), (g.dist < 2.0).sum()))
    sub2 = g[g.dist < 2.0]
    print('   of the <2.0 A overlaps: KorA side-chain %d, KorA backbone %d, BOTH backbone (hard) %d'
          % ((sub2.kora_part == 'side chain').sum(), (sub2.kora_part == 'backbone').sum(), len(hard)))
    print('   contacts in the 2.0-2.5 A band (close, not overlapping): %d' % (len(g) - len(sub2)))
    print('   residues involved: %s' % ', '.join(sorted({x.split()[1] for x in g.kora})))
    print(g.head(8).to_string(index=False))
