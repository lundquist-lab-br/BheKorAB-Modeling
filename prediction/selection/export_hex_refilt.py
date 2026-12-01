"""Hexamer re-export after the duplex integrity and fold-back tests.

Adds the two tests that the hook and clash screens cannot see: every base pair
intact (bp_integrity.csv) and no fold-back of the duplex onto itself
(selfapproach.csv, minimum approach of pairs more than 20 bp apart at least
30 A). On top of those, four or more clean hooks and no hook-region clash.
Writes hex_refilt/ and hex_refilt_manifest.csv.
"""
import pandas as pd, shutil, os
fs = pd.read_csv('final_screen.csv'); sa = pd.read_csv('selfapproach.csv'); bp = pd.read_csv('bp_integrity.csv')
d = fs.merge(sa, on=['arm','model']).merge(bp[['arm','model','frac_paired','n_broken','worst_pair_A']], on=['arm','model'])
h = d[d.arm.str.startswith('hex')]
sel = h[(h.frac_paired==1.0)&(h.min_far_approach>=30)&(h.rod_valid==1)&(h.hooks_clean>=4)&(h.hook_clash_2p2==0)]
sel = sel.sort_values(['hooks_clean','dimers_engaged_sum','other_clash_2p0'], ascending=[False,False,True]).reset_index(drop=True)
src={'hex_b1':'ens/korab_hex_alt100_b1','hex_b2':'ens/korab_hex_alt100_b2'}
os.makedirs('hex_refilt', exist_ok=True)
for f in os.listdir('hex_refilt'): os.remove('hex_refilt/'+f)
rows=[]
for i,(_,r) in enumerate(sel.iterrows(),1):
    dst=f"hex_refilt/rank{i:02d}_{r.arm}_model{int(r.model)}_clean{int(r.hooks_clean)}of6_dimers{int(r.dimers_engaged_sum)}of2.pdb"
    shutil.copy(f"{src[r.arm]}/result_model_{int(r.model)}.pdb", dst)
    rows.append(dict(rank=i, file=os.path.basename(dst), arm=r.arm, model=int(r.model),
        hooks_inserted=int(r.hooks_inserted), hooks_clean=int(r.hooks_clean),
        hook_major_per_chain=r.hook_major_per_chain, hook_clashes_2p2=int(r.hook_clash_2p2),
        other_clashes_2p0=int(r.other_clash_2p0), kora_dimers_engaged=int(r.dimers_engaged_sum),
        dimer_major=r.dimer_major, bp_fully_paired=True,
        min_far_approach_A=round(r.min_far_approach,1), confidence=round(r.confidence,4), iptm=round(r.iptm,4)))
m=pd.DataFrame(rows); m.to_csv('hex_refilt/manifest.csv',index=False); m.to_csv('hex_refilt_manifest.csv',index=False)
print(m[['rank','arm','model','hooks_clean','kora_dimers_engaged','other_clashes_2p0','min_far_approach_A']].to_string(index=False))
