"""Project-standard buckle diagnostic applied to the four MD starting structures.

The established marker (prior analysis, 3 weeks ago) is the pair of backbone
hydrogen bonds O(20)-N(24) and O(21)-N(25) in the KorB oligomerisation helix:
2.77 / 3.00 A when intact, opening to 6.02 / 6.07 A when the helix buckles,
which swings the helix bend from 17.3 deg to 47.1 deg.  Anything under ~3.5 A
is an intact alpha-helical hydrogen bond.
"""
import numpy as np, pandas as pd

def bb(path):
    out = {}
    for l in open(path):
        if not l.startswith('ATOM  '): continue
        an = l[12:16].strip()
        if an not in ('O', 'N'): continue
        out.setdefault(l[21], {})[(int(l[22:26]), an)] = np.array(
            [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return out

rows = []
for path, label in (('composite_arriving.pdb', 'DS2 model200 (korab_arriving / korab_nodna)'),
                    ('ds1_nodna.pdb', 'DS1 model335 (korab_ds1_dna / korab_ds1_nodna)')):
    d = bb(path)
    korb = [c for c in sorted(d) if max(r for r, _ in d[c]) == 89]
    for ch in korb:
        m = d[ch]
        for i in range(2, 33):
            if (i, 'O') in m and (i + 4, 'N') in m:
                rows.append(dict(structure=label, chain=ch, bond='O%d-N%d' % (i, i + 4),
                                 i=i, dist=round(float(np.linalg.norm(m[(i, 'O')] - m[(i + 4, 'N')])), 2)))
d = pd.DataFrame(rows)
d.to_csv('buckle_check.csv', index=False)

print('The two diagnostic bonds:')
diag = d[d.bond.isin(['O20-N24', 'O21-N25'])]
print(diag.pivot_table(index=['structure', 'chain'], columns='bond', values='dist').to_string())
print('\nAny backbone H-bond open beyond 3.5 A in residues 2-32:')
bad = d[d.dist > 3.5]
print(bad.to_string(index=False) if len(bad) else '  none - every i,i+4 hydrogen bond of the helix is intact')
print('\nsummary of O(i)-N(i+4) over residues 2-32, per chain:')
print(d.groupby(['structure', 'chain']).dist.agg(['mean', 'min', 'max']).round(2).to_string())
