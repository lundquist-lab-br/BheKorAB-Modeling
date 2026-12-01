"""Per-arm aggregation of the KorA-KorB interface comparison.

Runs after `kab_compare.py` has built, for each arm, the per-model table (`R`),
the per-pair frequency table (`F`) and the interface-pLDDT table (`ip`); this
step adds the convergence summary and writes the three tables
kab_arm_models.csv, kab_arm_pairs.csv and kab_arm_summary.csv.

Kept as the exact aggregation that produced those files: it expects `R`, `F`,
`ip` and `tags` in the namespace, so run it after `kab_compare.py` in the same
session (`python -i kab_compare.py` then `exec(open(...).read())`) rather than on
its own. The statistics it prints are the full-length against DBD-only and
restrained against unrestrained comparisons.
"""
from scipy.stats import mannwhitneyu
print('%-32s %6s %8s %8s'%('arm','top','top5_med','n>=0.5'))
conv=[]
for t in tags:
    f=F[t].sort_values('frac',ascending=False)
    conv.append(dict(arm=t, top_pair='KorA%d-KorB%d'%(f.iloc[0].kora,f.iloc[0].korb),
                     top_frac=f.iloc[0].frac, top5_median=round(f.head(5).frac.median(),3),
                     n_pairs_ge50pct=int((f.frac>=0.5).sum())))
    print('%-32s %6.2f %8.2f %8d'%(t,f.iloc[0].frac,f.head(5).frac.median(),(f.frac>=0.5).sum()))
convdf=pd.DataFrame(conv)
a=ip[ip.arm=='fulllen_2+2_dna40_unrestrained'].iplddt
b=ip[ip.arm=='dbd_2+2_dna40_unrestrained'].iplddt
c=ip[ip.arm=='fulllen_2+2_trw40_restrained'].iplddt
print('\ninterface pLDDT  full-length %.1f vs DBD-only %.1f   p=%.2e'%(a.median(),b.median(),mannwhitneyu(a,b).pvalue))
print('interface pLDDT  full-length restrained %.1f vs unrestrained %.1f   p=%.2e'%(c.median(),a.median(),mannwhitneyu(c,a).pvalue))
na=R['fulllen_2+2_dna40_unrestrained'].n_atom; nb=R['dbd_2+2_dna40_unrestrained'].n_atom
print('interface SIZE   full-length %.0f vs DBD-only %.0f atoms  p=%.3f'%(na.median(),nb.median(),mannwhitneyu(na,nb).pvalue))

models=pd.concat(R.values()).merge(ip, on=['arm','model','n_atom'], how='outer')
pairs=pd.concat(F.values())
summ=(models.groupby('arm').agg(n_models=('model','size'), atom_contacts=('n_atom','median'),
        res_pairs=('n_res','median'), olig_contacts=('n_olig','median'),
        iface_plddt=('iplddt','median')).round(1)
      .merge(convdf.set_index('arm'), left_index=True, right_index=True))
models.to_csv('kab_arm_models.csv',index=False); pairs.to_csv('kab_arm_pairs.csv',index=False)
summ.to_csv('kab_arm_summary.csv')
print(summ.to_string())
