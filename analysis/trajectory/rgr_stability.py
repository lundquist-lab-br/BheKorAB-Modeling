"""AT-hook stability in the tetramer runs: per-chain minimum distance from the
R66/R68 guanidinium nitrogens to minor-groove acceptors, and occupancy at the
3.5 A cutoff. Writes korb_rgr_stability.csv.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import numpy as np, MDAnalysis as mda, os, collections, pandas as pd
from MDAnalysis.lib.distances import distance_array

D=KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_16nov"
SETS={"cis rep1":("cis_nowat.psf","cis_rep1.dcd"),"cis rep2":("cis_nowat.psf","cis_rep2.dcd"),
      "straddle rep1":("straddle_nowat.psf","str_rep1.dcd"),"straddle rep2":("straddle_nowat.psf","str_rep2.dcd")}
PRO=["PROA","PROB","PROC","PROD"]; DT=0.5
ACC="(segid DNAA DNAB) and ((resname ADE GUA and name N3) or (resname CYT THY and name O2))"
rgr={}; bend={}; occ={}
for lab,(p,d) in SETS.items():
    u=mda.Universe(os.path.join(D,p),os.path.join(D,d)); nf=len(u.trajectory)
    acc=u.select_atoms(ACC)
    g={(s,r):u.select_atoms(f"segid {s} and resid {r} and name NE CZ NH1 NH2") for s in PRO for r in (66,68)}
    ca={s:{k:u.select_atoms(f"segid {s} and name CA and resid {k}") for k in ("5:9","13:17","26:30","34:38")} for s in PRO}
    hv={s:(lambda a:a[[not n.startswith("H") for n in a.names]])(u.select_atoms(f"segid {s}")) for s in PRO}
    R={k:[] for k in g}; B={s:[] for s in PRO}
    O={pr:collections.Counter() for pr in [("DS1","PROB","PROC"),("DS2","PROA","PROB"),("DS2","PROC","PROD")]}
    nused=0
    for j,ts in enumerate(u.trajectory):
        box=ts.dimensions
        for k,sel in g.items(): R[k].append(float(distance_array(sel.positions,acc.positions,box=box).min()))
        for s in PRO:
            cc={k:ca[s][k].center_of_mass() for k in ca[s]}
            v1=cc["13:17"]-cc["5:9"]; v2=cc["34:38"]-cc["26:30"]
            B[s].append(float(np.degrees(np.arccos(np.clip(np.dot(v1,v2)/np.linalg.norm(v1)/np.linalg.norm(v2),-1,1)))))
        if j*DT>=10:
            nused+=1
            for pr in O:
                _,a,b=pr
                m=distance_array(hv[a].positions,hv[b].positions,box=box)<4.5
                for ridx in np.unique(hv[a].resids[np.where(m.any(1))[0]]): O[pr][("A",int(ridx))]+=1
                for ridx in np.unique(hv[b].resids[np.where(m.any(0))[0]]): O[pr][("B",int(ridx))]+=1
    rgr[lab]={k:np.array(v) for k,v in R.items()}; bend[lab]={s:np.array(v) for s,v in B.items()}
    occ[lab]=(O,nused)
    print(f"{lab}: {nf} frames ({nf*DT:.1f} ns), {nused} used after 10 ns discard")

st={lab:int(10/DT) for lab in SETS}
rows=[]
for lab in ["cis rep1","cis rep2","straddle rep1"]:
    for r in (68,66):
        for s in PRO:
            x=rgr[lab][(s,r)][st[lab]:]
            rows.append(dict(system=lab,protomer=s,res=f"Arg{r}",mean=x.mean(),sd=x.std(),
                             frac_below_3_5=float((x<3.5).mean())))
pd.DataFrame(rows).to_csv("korb_rgr_stability.csv",index=False)