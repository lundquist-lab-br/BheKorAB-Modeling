"""Persistence of the conserved hydrophobic core pairs of DS1 and DS2.

Two steps in one file. The first pools the six tetramer replicas after the 10 ns
discard and records, for every ordered pair of core residues across each
interface, the fraction of frames within 4.5 A; it runs under the MDAnalysis
environment and caches its output as JSON. The second symmetrises each pair
(i-j and j-i are the same contact seen from either chain), averages the two DS2
interfaces, and writes korb_core_pair_persistence.csv with a column marking
which pairs the published Figure E shows.

The residue lists are the DS1 and DS2 core sets of `docs/conventions.md`; the
interface assignment B-C for DS1 and A-B / C-D for DS2 is the tetramer rod
order, not a chain-letter convention that can be relabelled.
"""
# ---- step 1: occupancy from the trajectories (MDAnalysis environment) ----
"""
 2>&1 | grep -v Warning
import numpy as np, MDAnalysis as mda, warnings, itertools, json
from MDAnalysis.lib.distances import distance_array
warnings.filterwarnings('ignore')
import os
D=os.environ.get('KORAB_DATA', os.path.expanduser('~/KorAB')) + '/BheKorB_tetramer_w_DNA/strided_23nov'
DS1=[3,6,9,13,17]; DS2=[32,35,36,43,46,47]
IF=[('PROB','PROC','DS1 B-C',DS1),('PROA','PROB','DS2 A-B',DS2),('PROC','PROD','DS2 C-D',DS2)]
SYS=[('cis','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
     ('straddle','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])]
acc={}
for sysname,psf,reps in SYS:
    for rep in reps:
        u=mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        groups={}
        for a,b,l,res in IF:
            for seg in (a,b):
                for r in res:
                    groups[(seg,r)]=u.select_atoms(f'segid {seg} and resid {r} and not name H*')
        n=0
        for fi,ts in enumerate(u.trajectory):
            t=0.1+0.5*fi
            if t<=10: continue
            if t>160.0001: break
            n+=1
            for a,b,l,res in IF:
                for i in res:
                    gi=groups[(a,i)]
                    for j in res:
                        d=distance_array(gi.positions, groups[(b,j)].positions).min()
                        acc[(l,i,j)]=acc.get((l,i,j),0)+(d<4.5)
        acc[('n',l,rep)]=n
NF=6*300
rows=[]
for (l,i,j),v in acc.items():
    if l=='n': continue
    rows.append((l,i,j,v/NF))
import collections
best=collections.defaultdict(list)
for l,i,j,f in rows: best[l].append((f,i,j))
for l in ('DS1 B-C','DS2 A-B','DS2 C-D'):
    top=sorted(best[l], reverse=True)[:10]
    print(f'--- {l}: top ordered pairs by fraction of frames within 4.5 A (pooled, 6 replicas, after 10 ns)')
    print('   ', ', '.join(f'{i}-{j} {f:.2f}' for f,i,j in top))
json.dump([[l,i,j,f] for l,i,j,f in rows], open('/tmp/corepairs.json','w'))
"""

# ---- step 2: symmetrise and write the table ----
import json, collections
rows = json.load(open('/tmp/corepairs.json'))
f = {(l,i,j): v for l,i,j,v in rows}
AA = {3:'L',6:'L',9:'M',13:'I',17:'L',32:'I',35:'I',36:'A',43:'I',46:'L',47:'V'}
def sym(l, i, j):
    return (f.get((l,i,j),0) + f.get((l,j,i),0))/2
published = [('DS1 B-C',6,17), ('DS1 B-C',9,13), ('DS2 A-B',32,35), ('DS2 A-B',46,43), ('DS2 A-B',47,47)]
print('published rows, symmetric fraction of frames within 4.5 Å:')
for l,i,j in published:
    extra = ''
    if l.startswith('DS2'):
        extra = f" | DS2 C-D {sym('DS2 C-D',i,j):.2f}"
    print(f'   {l} {AA[i]}{i}-{AA[j]}{j}: {sym(l,i,j):.2f}{extra}')
print()
for l, res in (('DS1 B-C',[3,6,9,13,17]), ('DS2 A-B',[32,35,36,43,46,47]), ('DS2 C-D',[32,35,36,43,46,47])):
    pairs = sorted({tuple(sorted((i,j))) for i in res for j in res}, key=lambda p: -sym(l,*p))
    print(f'{l} ranked (symmetric):')
    print('   ' + ', '.join(f'{AA[i]}{i}-{AA[j]}{j} {sym(l,i,j):.2f}' for i,j in pairs[:8]))

DS1R=[3,6,9,13,17]; DS2R=[32,35,36,43,46,47]
shown = {('DS1',6,17), ('DS1',9,13), ('DS2',32,35), ('DS2',43,46), ('DS2',47,47)}
rows_out=[]
for i,j in sorted({tuple(sorted((a,b))) for a in DS1R for b in DS1R}):
    v = sym('DS1 B-C',i,j)
    rows_out.append(('DS1', i, j, v, [v], ('DS1',i,j) in shown))
for i,j in sorted({tuple(sorted((a,b))) for a in DS2R for b in DS2R}):
    ab, cd = sym('DS2 A-B',i,j), sym('DS2 C-D',i,j)
    rows_out.append(('DS2', i, j, (ab+cd)/2, [ab,cd], ('DS2',i,j) in shown))
rows_out.sort(key=lambda r: -r[3])
print(f'{"pair":>12} {"iface":>5} {"A-B":>6} {"C-D":>6} {"overall":>8}  shown')
nz=0
for g,i,j,ov,parts,sh in rows_out:
    if ov < 0.005: continue
    nz+=1
    p = f'{AA[i]}{i}-{AA[j]}{j}'
    cols = f'{parts[0]:6.2f} {parts[1]:6.2f}' if len(parts)==2 else f'{parts[0]:6.2f} {"":>6}'
    print(f'{p:>12} {g:>5} {cols} {ov:8.2f}  {"YES" if sh else ""}')
print(f'\n{nz} pairs with any contact; {len(rows_out)-nz} never within 4.5 Å')

import csv
with open('korb_core_pair_persistence.csv','w',newline='') as fh:
    w=csv.writer(fh)
    w.writerow(['pair','interface_group','DS2_A_B_or_DS1_B_C','DS2_C_D','overall','currently_in_FigE'])
    for g,i,j,ov,parts,sh in rows_out:
        w.writerow([f'{AA[i]}{i}-{AA[j]}{j}', g, round(parts[0],3),
                    round(parts[1],3) if len(parts)==2 else '', round(ov,3), 'yes' if sh else 'no'])
print(open('korb_core_pair_persistence.csv').read()[:300])
