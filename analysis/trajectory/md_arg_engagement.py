"""Arg66 and Arg68 engagement over the tetramer trajectories.

For every KorB protomer of every replica, the minimum distance from the Arg66
and Arg68 guanidinium nitrogens to a minor-groove acceptor and to a phosphate
oxygen, every tenth frame of the strided copies. Writes md_arg_engagement.csv
and prints, per residue, the median distances and the percentage of frames
within 4 A of each. The MD counterpart of `hook_arg_detail.py`.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))

import MDAnalysis as mda, numpy as np, pandas as pd, glob, os
B=KORAB_DATA + '/BheKorB_tetramer_w_DNA/strided_23nov'
MINOR="(nucleic and name N3 O2 N2)"
PHOSs="(nucleic and name P O1P O2P OP1 OP2)"
rows=[]
for topo,pref in (('cis_nowat.psf','cis_rep'),('straddle_nowat.psf','str_rep')):
    for rep in (1,2,3):
        dcd=os.path.join(B,'%s%d.dcd'%(pref,rep))
        if not os.path.exists(dcd): continue
        u=mda.Universe(os.path.join(B,topo), dcd)
        segs=sorted({s.segid for s in u.segments if s.segid.startswith('PRO')})
        minor=u.select_atoms(MINOR); phos=u.select_atoms(PHOSs)
        sel={}
        for sg in segs:
            for r_ in (66,68):
                sel[(sg,r_)]=u.select_atoms("segid %s and resid %d and name NE NH1 NH2"%(sg,r_))
        for ts in u.trajectory[::10]:
            from MDAnalysis.lib.distances import distance_array
            mpos=minor.positions; ppos=phos.positions
            for sg in segs:
                for r_ in (66,68):
                    g=sel[(sg,r_)].positions
                    if len(g)==0: continue
                    rows.append(dict(sys=pref, rep=rep, seg=sg, resid=r_, frame=ts.frame,
                                     dmin=float(distance_array(g,mpos,box=ts.dimensions).min()),
                                     dpho=float(distance_array(g,ppos,box=ts.dimensions).min())))
M=pd.DataFrame(rows)
M.to_csv('md_arg_engagement.csv',index=False)
g=M.groupby('resid').agg(n=('dmin','size'), med_minor=('dmin','median'), med_phos=('dpho','median'))
g['pct_minor_lt4']=M.groupby('resid').dmin.apply(lambda s:(s<4.0).mean()*100)
g['pct_phos_lt4']=M.groupby('resid').dpho.apply(lambda s:(s<4.0).mean()*100)
print(g.round(2).to_string())
