"""Export of the 1 December arms: hexamer v2 and the 42-residue-restraint tetramer.

Hexamer v2 keeps models with at least five of six clean hooks, no hook-region
clash, both KorA dimers engaged, an intact non-folded duplex and the intended
rod topology, ranked on clean hooks then ipTM. The tetramer takes the top eight
of its own screen. Each set is written with a manifest carrying the full metric
row for every exported model.

Expects the screen tables `hx` and `tsel` from `screen_dec1.py` in the
namespace.
"""
import pandas as pd

import os, shutil, glob
SRC={'hex_v2_c1':'ens/korab_hex_v2_80bp_s10_c1','hex_v2_c2':'ens/korab_hex_v2_80bp_s10_c2',
     'tet42':'ens/korab_tet42_60bp_hexrest','fl40':'ens/korab_dimer_fl40_unrest'}
def srcdir(arm):
    f=SRC[arm]
    return f if glob.glob(os.path.join(f,'result_model_*.pdb')) else os.path.join(f,'predictions','result')

def stage(name, rows, tag):
    out=name; shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
    man=[]
    for i,(_,r) in enumerate(rows.iterrows(),1):
        src=os.path.join(srcdir(r.arm), r.file)
        dst='%s/rank%02d_%s_model%d_clean%dof%d_dimers%d_iptm%.2f.pdb'%(
            out,i,r.arm,int(r.model),int(r.hooks_clean),int(r.n_korb),int(r.dimers_engaged_sum),r.iptm)
        shutil.copy(src,dst)
        man.append(dict(rank=i, arm=r.arm, model=int(r.model), file=os.path.basename(dst),
            hooks_clean='%d/%d'%(int(r.hooks_clean),int(r.n_korb)),
            hooks_inserted=int(r.hooks_inserted),
            hook_clash_2p2=int(r.hook_clash_2p2), other_clash_2p0=int(r.other_clash_2p0),
            worst_other_A=r.worst_other_A,
            kora_dimers_engaged=int(r.dimers_engaged_sum), dimer_major=r.dimer_major,
            topology=r.topology, frac_paired=r.frac_paired,
            min_far_approach_A=round(r.min_far_approach,1),
            iptm=round(r.iptm,3), confidence=round(r.confidence_score,3),
            hook_major_per_chain=r.hook_major_per_chain, hook_detail=r.hook_detail))
    pd.DataFrame(man).to_csv('%s/%s_manifest.csv'%(out,tag), index=False)
    return out, len(man)

hsel=hx[(hx.hooks_clean>=5)&(hx.hook_clash_2p2==0)&(hx.dimers_engaged_sum==2)&hx.dna_ok&hx.topo_ok]\
      .sort_values(['hooks_clean','iptm'],ascending=False)
print(stage('hexamer_v2_best', hsel, 'hexamer_v2'))
print(stage('tetramer42_best', tsel.head(8), 'tetramer42'))
for f_ in sorted(os.listdir('hexamer_v2_best')): print(' ', f_)
print()
for f_ in sorted(os.listdir('tetramer42_best')): print(' ', f_)
