import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import MDAnalysis as mda, numpy as np, warnings, pandas as pd
warnings.filterwarnings('ignore')
D=KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"

def cam_and_scores(ca, resids, helix, dbd, dbd_helix, end, prev):
    """camera by the figure rule, then where the DBD helix projects"""
    idx={r:i for i,r in enumerate(resids)}
    sel=lambda lo,hi: ca[[idx[r] for r in range(lo,hi+1)]]
    ax=sel(*helix); e1=np.linalg.svd(ax-ax.mean(0))[2][0]
    if np.dot(ax[-1]-ax[0], e1) < 0: e1=-e1
    up=sel(*dbd).mean(0); v=up-ca.mean(0); v-=e1*np.dot(v,e1); e2=v/np.linalg.norm(v)
    R=np.vstack([e1,e2,np.cross(e1,e2)])
    if np.linalg.det(R)<0: R[2]=-R[2]
    dc=sel(*dbd).mean(0); hc=sel(*dbd_helix).mean(0)
    d=R@(hc-dc)
    roll=float(np.degrees(np.arctan2(d[1], d[0])))      # in-plane direction, 180 = left
    e=sel(*end).mean(0); p=sel(*prev).mean(0)
    u=e-p; u/=np.linalg.norm(u); w=dc-e; L=float(np.linalg.norm(w)); w/=L
    hinge=float(np.degrees(np.arccos(np.clip(u@w,-1,1))))
    return roll, hinge, L

P,resids=[],[]
for l in open('figp/hns_protomer.pdb'):
    if l.startswith('ATOM') and l[12:16].strip()=='CA':
        resids.append(int(l[22:26])); P.append([float(l[30+8*i:38+8*i]) for i in range(3)])
hr,hh,hl = cam_and_scores(np.array(P), resids, (23,68),(91,137),(117,126),(79,83),(74,78))
print('H-NS: DBD-helix direction %.0f deg (180 = left of the domain), hinge %.0f deg, distance %.0f A' % (hr,hh,hl))

rows=[]
for arch,psf,reps in (('same-face','cis_nowat.psf',['cis_rep1','cis_rep2','cis_rep3']),
                      ('alternating-face','straddle_nowat.psf',['str_rep1','str_rep2','str_rep3'])):
    for rep in reps:
        u=mda.Universe(f'{D}/{psf}', f'{D}/{rep}.dcd')
        sel={s:u.select_atoms(f'segid {s} and name CA') for s in ('PROA','PROB','PROC','PROD')}
        rr=list(sel['PROA'].resids)
        for i,ts in enumerate(u.trajectory):
            t=0.1+0.5*i
            if t<=10 or t>160 or i%10: continue
            for s in sel:
                r,h,L=cam_and_scores(sel[s].positions, rr, (3,39),(61,89),(71,79),(44,48),(39,43))
                rows.append({'arch':arch,'rep':rep,'seg':s,'t':t,'roll':r,'hinge':h,'dist':L})
df=pd.DataFrame(rows)
def angdiff(a,b): return np.abs((a-b+180)%360-180)
df['droll']=angdiff(df.roll, hr); df['dhinge']=np.abs(df.hinge-hh)
print('\nKorB over %d frames: DBD-helix direction %.0f to %.0f deg, difference from H-NS %.0f to %.0f (median %.0f)'
      % (len(df), df.roll.min(), df.roll.max(), df.droll.min(), df.droll.max(), df.droll.median()))
ok=df[(df.droll<50)&(df.dhinge<20)]
print('frames with roll within 50 deg AND hinge within 20 deg of H-NS: %d of %d' % (len(ok), len(df)))
df['score']=np.hypot(df.droll/40.0, df.dhinge/20.0)
print('\nbest 8:')
print(df.nsmallest(8,'score')[['arch','rep','seg','t','roll','hinge','dist','droll','dhinge']].round(1).to_string(index=False))
df.to_csv('korb_dbd_roll.csv', index=False)
