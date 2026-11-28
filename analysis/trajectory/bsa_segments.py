import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, json
from Bio.PDB.StructureBuilder import StructureBuilder
from Bio.PDB.SASA import ShrakeRupley
warnings.filterwarnings('ignore')
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMIN, TMAX, DT, STRIDE = 10.0, 160.0, 0.5, 20
IFACE = [('PROA','PROB','DS2 A-B'), ('PROB','PROC','DS1 B-C'), ('PROC','PROD','DS2 C-D')]
ARCH = [('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
        ('alternating-face','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])]
sr = ShrakeRupley()
def mk(ags):
    sb = StructureBuilder(); sb.init_structure('s'); sb.init_model(0)
    for ci, ag in enumerate(ags):
        sb.init_chain(chr(65+ci)); sb.init_seg('   '); last=None
        for a in ag:
            if a.resid != last: sb.init_residue(a.resname,' ',int(a.resid),' '); last=a.resid
            el = a.name[0] if a.name[0] in 'CNOSP' else 'C'
            sb.init_atom(a.name, np.zeros(3), 0.0, 1.0, ' ', a.name, None, element=el)
    st = sb.get_structure(); return st, list(st.get_atoms())
def per_res(st, atoms, pos):
    for a,p in zip(atoms,pos): a.coord = p.astype(float)
    sr.compute(st, level='R')
    out={}
    for ch in st[0]:
        for r in ch: out[(ch.id, r.id[1])] = r.sasa
    return out
acc = {}
for arch, psf, reps in ARCH:
    for rep in reps:
        u = mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel = {s: u.select_atoms(f'segid {s} and protein and not name H*') for s in ('PROA','PROB','PROC','PROD')}
        built = {lab: (mk([sel[a]]), mk([sel[b]]), mk([sel[a],sel[b]])) for a,b,lab in IFACE}
        for i, ts in enumerate(u.trajectory):
            t = 0.1 + DT*i
            if t <= TMIN or t > TMAX+1e-6 or i % STRIDE: continue
            for a,b,lab in IFACE:
                (sa,aa),(sb_,ab),(sc,ac) = built[lab]
                pa, pb = sel[a].positions, sel[b].positions
                ra = per_res(sa,aa,pa); rb = per_res(sb_,ab,pb)
                rc = per_res(sc,ac,np.vstack([pa,pb]))
                d = acc.setdefault((arch,lab), {})
                for (ch,res),v in rc.items():
                    free = ra[('A',res)] if ch=='A' else rb[('A',res)]
                    d[res] = d.get(res,0.0) + (free - v)
                d['_n'] = d.get('_n',0) + 1
SEG = {'DS1 1-21':(1,21), 'helix 22-39':(22,39), '310 43-46 and 40-48':(40,48), 'linker 49-60':(49,60), 'DBD 61-89':(61,89)}
print(f'{"":34s}' + ''.join(f'{k:>22s}' for k in SEG) + '      total')
for key in sorted(acc):
    d = acc[key]; n = d.pop('_n')
    tot = sum(v for k,v in d.items() if isinstance(k,int))/n
    line = f'{key[0]+" "+key[1]:34s}'
    for k,(lo,hi) in SEG.items():
        s = sum(v for r,v in d.items() if isinstance(r,int) and lo<=r<=hi)/n
        line += f'{s:12.0f} ({100*s/tot:4.1f}%)'
    print(line + f'{tot:11.0f}')
json.dump({f'{k[0]}|{k[1]}': {str(r): v for r,v in d.items()} for k,d in acc.items()}, open('korb_bsa_segments.json','w'))
