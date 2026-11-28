# -*- coding: utf-8 -*-
"""Protomer renders: coordinates pre-rotated into the view frame, VMD default camera."""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import json, subprocess, os
import numpy as np
from PIL import Image
VMD=_os.path.join(KORAB_VMD, "vmd_MACOSXARM64")
TACHYON=_os.path.join(KORAB_VMD, "tachyon_MACOSXARM64")
STRIDE=_os.path.join(KORAB_VMD, "stride_MACOSXARM64")
INFO=json.load(open('info.json'))
RES=(2400, 2400)
REG={'korb':[('DS1',1,21,10,(0.122,0.467,0.706)),('junction',22,24,11,(0.55,0.55,0.60)),
             ('DS2',25,48,12,(0.902,0.624,0.137)),('linker',49,60,13,(0.55,0.55,0.60)),
             ('DBD',61,89,14,(0.106,0.620,0.467))],
     'hns':[('site 1',1,40,10,(0.122,0.467,0.706)),('junction',41,56,11,(0.55,0.55,0.60)),
            ('site 2',57,83,12,(0.902,0.624,0.137)),('linker',84,90,13,(0.55,0.55,0.60)),
            ('DBD',91,137,14,(0.106,0.620,0.467))]}
STICKS={'korb':[66,67,68],'hns':[112,113,114]}
CARTOON='NewCartoon 0.30 24.0 4.1 0'

def write_view(tag):
    src=f'{tag}_protomer.pdb'; R=np.array(INFO[tag]['R']); C=np.array(INFO[tag]['centre'])
    out=[]; coords={}
    for l in open(src):
        if not l.startswith('ATOM'): continue
        p=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
        q=R@(p-C)
        out.append(l[:30]+'%8.3f%8.3f%8.3f'%tuple(q)+l[54:])
        coords[(int(l[22:26]), l[12:16].strip())]=q
    open(f'{tag}_view.pdb','w').write(''.join(out)+'END\n')
    return coords

def stride_ss(pdb):
    o=subprocess.run([STRIDE,pdb],capture_output=True,text=True).stdout
    d={}
    for l in o.split('\n'):
        if l.startswith('ASG'): d.setdefault(l[24],[]).append(int(l[11:15]))
    return d

def run(tcl, name):
    open(f'{name}.tcl','w').write('\n'.join(tcl)+'\n')
    r=subprocess.run([VMD,'-dispdev','text','-e',f'{name}.tcl'],capture_output=True,text=True)
    assert os.path.exists(f'{name}.dat'), r.stdout[-1500:]
    rr=subprocess.run([TACHYON,f'{name}.dat','-res',str(RES[0]),str(RES[1]),
                       '-aasamples','4','-format','TARGA','-o',f'{name}.tga'],capture_output=True,text=True)
    assert os.path.exists(f'{name}.tga'), rr.stdout[-600:]
    Image.open(f'{name}.tga').convert('RGB').save(f'{name}.png')

PRE=['display projection Orthographic','display depthcue off','display culling off',
     'axes location Off','color Display Background white',
     'material change ambient AOChalky 0.08','material change diffuse AOChalky 1.00',
     'material change specular AOChalky 0.12','material change shininess AOChalky 0.40']
out={}
for tag in ('korb','hns'):
    coords=write_view(tag)
    tcl=[f'mol new {tag}_view.pdb type pdb waitfor all','mol delrep 0 top']+PRE
    for code,res in stride_ss(f'{tag}_view.pdb').items():
        tcl+=['set s [atomselect top "resid %s"]'%' '.join(map(str,res)),
              '${s} set structure %s'%code,'${s} delete']
    for name,a,b,cid,rgb in REG[tag]:
        tcl.append(f'color change rgb {cid} {rgb[0]} {rgb[1]} {rgb[2]}')
        tcl+=[f'mol representation {CARTOON}',f'mol color ColorID {cid}',
              f'mol selection {{resid {a} to {b}}}','mol material AOChalky','mol addrep top']
    sel=' '.join(map(str,STICKS[tag]))
    tcl+=['mol representation Licorice 0.19 30.0 30.0','mol color Name',
          f'mol selection {{resid {sel} and noh and not name N C O}}','mol material AOChalky','mol addrep top']
    tcl+=[f'render Tachyon {tag}_m.dat','quit']
    run(tcl, f'{tag}_m')
    # calibration: three spheres at known view-frame points, same molecule loaded
    pts=[np.array([0.,0.,0.]), np.array([20.,0.,0.]), np.array([0.,20.,0.])]
    tcl=[f'mol new {tag}_view.pdb type pdb waitfor all','mol delrep 0 top']+PRE+['graphics top delete all']
    for c,q in zip((1,7,0),pts):
        tcl.append(f'graphics top color {c}')
        tcl.append('graphics top sphere {%.3f %.3f %.3f} radius 1.0 resolution 30'%tuple(q))
    tcl+=[f'render Tachyon {tag}_cal.dat','quit']
    run(tcl, f'{tag}_cal')
    im=np.array(Image.open(f'{tag}_cal.png').convert('RGB')).astype(int)
    pos={}
    for k,rgb in (('o',(255,0,0)),('x',(0,255,0)),('y',(0,0,255))):
        m=np.abs(im-np.array(rgb)).sum(2)<200
        assert m.sum()>0,(tag,k)
        ys,xs=np.nonzero(m); pos[k]=np.array([xs.mean(),ys.mean()])
    sx=(pos['x']-pos['o'])/20.; sy=(pos['y']-pos['o'])/20.
    print(f'{tag}: origin px {pos["o"].round(1)}  x axis {sx.round(3)} px/A  y axis {sy.round(3)} px/A')
    out[tag]=dict(origin=pos['o'].tolist(), ex=sx.tolist(), ey=sy.tolist(),
                  coords={f'{r}|{n}': v.tolist() for (r,n),v in coords.items()},
                  ss=INFO[tag]['ss'])
json.dump(out, open('map_p.json','w'))
print('wrote map_p.json')
