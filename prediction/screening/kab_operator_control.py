"""Does the KorA-KorB interface depend on the operator sequence or on KorB's length?

Three ensembles of the same 2 KorA + 2 KorB + 40 bp composition: the DBD-only
construct, the full-length construct on the superseded operator, and the
full-length construct on the current *trw* operator. Reports median interface
pLDDT, the top contact pair, the number of pairs present in at least half the
models, and the Jaccard overlap of the top 25 pairs between arms. Writes
kab_operator_control.csv.

Expects `KC` (the `kab_compare` module), `iface_plddt` and `FL` (the current
full-length ensemble directory) from the preceding step, and reads the
superseded-operator ensemble from `$KORAB_DATA`.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
import glob, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import kab_compare as KC

arms=[('ens/dbd2_kora2_dna40','dbd_2+2_dna40'),
      (KORAB_DATA + '/KorA/Boltz2/raw_ensembles/KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files','fulllen_2+2_OLD_operator'),
      (FL,'fulllen_2+2_CURRENT_operator')]
F={}; IP={}
for folder,tag in arms:
    _,fq,n=KC.run(folder,tag); F[tag]=fq
    pl=[iface_plddt(p) for p in sorted(glob.glob(os.path.join(folder,'result_model_*.pdb')))]
    IP[tag]=np.array([x[1] for x in pl if x])
    fs=fq.sort_values('frac',ascending=False)
    print('%-28s n=%3d | iface pLDDT %.1f | top pair %.2f | pairs>=50%% %2d'%(
        tag,n,np.median(IP[tag]),fs.iloc[0].frac,(fs.frac>=0.5).sum()))
tp=lambda fq,k=25: set(map(tuple,fq.nlargest(k,'frac')[['kora','korb']].values))
ks=list(F)
print('\nJaccard, top-25 pairs:')
for i in range(len(ks)):
    for j in range(i+1,len(ks)):
        A,B=tp(F[ks[i]]),tp(F[ks[j]]); print('  %-28s vs %-28s %.2f'%(ks[i],ks[j],len(A&B)/len(A|B)))
print('\niface pLDDT, CURRENT vs OLD operator: %.1f vs %.1f, p=%.2e'%(
    np.median(IP['fulllen_2+2_CURRENT_operator']),np.median(IP['fulllen_2+2_OLD_operator']),
    mannwhitneyu(IP['fulllen_2+2_CURRENT_operator'],IP['fulllen_2+2_OLD_operator']).pvalue))
print('iface pLDDT, CURRENT full-length vs DBD-only: %.1f vs %.1f, p=%.2e'%(
    np.median(IP['fulllen_2+2_CURRENT_operator']),np.median(IP['dbd_2+2_dna40']),
    mannwhitneyu(IP['fulllen_2+2_CURRENT_operator'],IP['dbd_2+2_dna40']).pvalue))
pd.concat([v.assign(arm=k) for k,v in F.items()]).to_csv('kab_operator_control.csv',index=False)
