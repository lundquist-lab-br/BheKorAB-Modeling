import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import subprocess, json, collections, os
STR=_os.path.join(KORAB_VMD, "stride_MACOSXARM64")
CH={'A':'PROA','B':'PROB','C':'PROC','D':'PROD'}
ss={}
lines=open('korb_cis_eq_end.pdb').read().splitlines()
for ch,seg in CH.items():
    sub=[l for l in lines if l.startswith('ATOM') and l[21]==ch]
    open('tmp/_c.pdb','w').write('\n'.join(sub)+'\nEND\n')
    out=subprocess.run([STR,'tmp/_c.pdb'],capture_output=True,text=True).stdout
    d=collections.defaultdict(list)
    for l in out.splitlines():
        if l.startswith('ASG'):
            d[l[24]].append(int(l[11:15]))
    ss[seg]={k:v for k,v in d.items()}
    print(seg, {k:len(v) for k,v in d.items()})
json.dump(ss, open('ss.json','w'))
