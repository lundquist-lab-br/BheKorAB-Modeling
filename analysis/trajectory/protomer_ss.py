import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import json, subprocess, os, re
import numpy as np
STRIDE = _os.path.join(KORAB_VMD, "stride_MACOSXARM64")
SEQ = "MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT"
one = lambda r: SEQ[r-1]

# one chain of the equilibration end state
src = 'figz/korb_cis_eq_end.pdb'
keep = [l for l in open(src) if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C']
open('chainC.pdb', 'w').write(''.join(keep) + 'END\n')
out = subprocess.run([STRIDE, 'chainC.pdb'], capture_output=True, text=True).stdout
ss = {}
for l in out.split('\n'):
    if l.startswith('ASG'):
        ss[int(l[11:15])] = l[24]
s = ''.join(ss.get(i, '-') for i in range(1, 90))
print('STRIDE:', s)
# collapse to elements
el, cur, start = [], None, None
for i, c in enumerate(s, 1):
    k = 'H' if c in 'HGI' else ('E' if c in 'EB' else '-')
    if k != cur:
        if cur in ('H', 'E') and i - start >= 3: el.append((cur, start, i - 1))
        cur, start = k, i
if cur in ('H', 'E') and 89 - start >= 2: el.append((cur, start, 89))
nh = ne = 0
names = []
for k, a, b in el:
    if k == 'H': nh += 1; names.append((f'a{nh}', a, b))
    else: ne += 1; names.append((f'b{ne}', a, b))
print('elements:')
for n, a, b in names:
    print(f'   {n}  {a:2d}-{b:2d}  {"".join(one(r) for r in range(a, b+1))}')
json.dump([{'name': n, 'first': a, 'last': b} for n, a, b in names], open('korb_ss.json', 'w'), indent=1)

P = json.load(open('korb_interface_pairs2.json'))
print('\npooled contact pairs above 90% of 900 frames')
for k in [x for x in P if '|' in x]:
    lst = [tuple(v) for v in P[k]['list']]
    uniq = sorted({tuple(sorted(v)) for v in lst})
    txt = ', '.join(f'{one(a)}{a}-{one(b)}{b}' for a, b in uniq)
    res = sorted({r for v in lst for r in v})
    print(f'\n{k}: {len(lst)} ordered, {len(uniq)} distinct')
    print('   contacts:', txt)
    print('   residues:', ' '.join(f'{one(r)}{r}' for r in res))
