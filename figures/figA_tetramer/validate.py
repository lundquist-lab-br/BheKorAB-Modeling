import numpy as np, MDAnalysis as mda, warnings, itertools
from MDAnalysis.lib.distances import distance_array
from MDAnalysis.analysis import align
warnings.filterwarnings('ignore')
PROT=['PROA','PROB','PROC','PROD']
def report(tag, path):
    u=mda.Universe(path)
    print(f'== {tag}')
    hv={p:u.select_atoms(f'segid {p} and not name H*') for p in PROT}
    for a,b,lab in (('PROA','PROB','DS2 A-B'),('PROB','PROC','DS1 B-C'),('PROC','PROD','DS2 C-D')):
        d=distance_array(hv[a].positions,hv[b].positions)
        print(f'   {lab}: min heavy-atom distance {d.min():.2f} A, contacts<4.5 {int((d<4.5).sum())}')
    acc=u.select_atoms('(resname ADE GUA DA DG and name N3) or (resname THY CYT DT DC and name O2)')
    for p in PROT:
        g68=u.select_atoms(f'segid {p} and resid 68 and name NE NH1 NH2')
        g66=u.select_atoms(f'segid {p} and resid 66 and name NE NH1 NH2')
        print(f'   {p}: Arg68 {distance_array(g68.positions,acc.positions).min():.2f} A, Arg66 {distance_array(g66.positions,acc.positions).min():.2f} A')
    def ca(p,a,b): return u.select_atoms(f'segid {p} and name CA and resid {a}:{b}')
    rs=[]
    for p,q_ in itertools.combinations(PROT,2):
        x=ca(p,1,48).positions.copy(); y=ca(q_,1,48).positions.copy()
        x-=x.mean(0); y-=y.mean(0)
        R,rms=align.rotation_matrix(x,y)
        rs.append((f'{p[-1]}{q_[-1]}',rms))
    print('   pairwise helix 1-48 RMSD after superposition:', ', '.join(f'{k} {v:.2f}' for k,v in rs))
import sys
for tag,path in (('end of equilibration (restrained k=0.1)','figz/korb_cis_eq_end.pdb'),
                 ('medoid frame used in the current Fig. Z','figz/korb_cis_rep1_medoid.pdb')):
    try: report(tag,path)
    except Exception as e: print('==',tag,'-> skipped:',e)
