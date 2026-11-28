import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import os,glob,json,numpy as np
A=KORAB_DATA + "/KorA/AF3/folds_23nov"
def comp(p):
    ch={}
    for l in open(p):
        if l.startswith('ATOM'):
            f=l.split()
            ch.setdefault(f[6],set()).add((int(f[8]),f[5]))
    out={}
    for c,v in ch.items():
        n=len(v); rn={x[1] for x in v}
        kind='DNA' if rn <= {'DA','DT','DG','DC'} else ('KorA' if n==97 else ('KorB' if n==89 else 'prot%d'%n))
        out.setdefault(kind,[]).append(n)
    return out
rows=[]
for d in sorted(os.listdir(A)):
    fd=os.path.join(A,d)
    if not os.path.isdir(fd): continue
    cifs=sorted(glob.glob(fd+'/*model_*.cif'))
    if not cifs: cifs=sorted(glob.glob(fd+'/*.cif'))
    if not cifs: continue
    cc=comp(cifs[0])
    js=sorted(glob.glob(fd+'/*summary_confidences_0.json'))+sorted(glob.glob(fd+'/*summary_confidences.json'))
    rank=iptm=None
    if js:
        j=json.load(open(js[0])); rank=j.get('ranking_score'); iptm=j.get('iptm')
    desc=', '.join(f'{k} x{len(v)}' + (f' ({v[0]} nt)' if k=='DNA' else '') for k,v in sorted(cc.items()))
    rows.append((d,len(cifs),desc,rank,iptm))
w=max(len(r[0]) for r in rows)
print(f"{'job':{w}}  n  composition                                 rank  iptm")
for d,n,desc,rank,iptm in rows:
    print(f"{d:{w}} {n:2d}  {desc:42s}  {('%.2f'%rank) if rank is not None else '  - '}  {('%.2f'%iptm) if iptm is not None else '  - '}")
