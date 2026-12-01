"""Strict export of the free-terminal tetramer ensemble, in three tiers.

Insertion is a guanidinium nitrogen within 3.5 A of a minor-groove acceptor and
clashes are every non-bonded pair below 2.0 A, not only backbone pairs. Tier 1 is
all four hooks inserted, clash-free, at least one engaged KorA dimer; tier 2
trades a hook for both dimers engaged; tier 3 keeps the three best of the
remainder. Writes strict_export/ and s20_strict_manifest.csv.
"""
import pandas as pd, shutil, os
df = pd.read_csv('s20_strict.csv'); v = df[df.rod_valid==1]
t1 = v[(v.hooks_ins35==4)&(v.n_clash==0)&(v.dimers_engaged>=1)].assign(tier=1)
t2 = v[(v.dimers_engaged==2)&(v.n_clash==0)].assign(tier=2)
t3 = v[(v.dimers_engaged==2)&(v.hooks_ins35>=3)].sort_values('worst_A', ascending=False).head(3).assign(tier=3)
sel = pd.concat([t1,t2,t3]).drop_duplicates('model')
os.makedirs('strict_export', exist_ok=True)
for f in os.listdir('strict_export'): os.remove(os.path.join('strict_export',f))
rows=[]
for _, r in sel.iterrows():
    src=f"ens/korab_tet_strfree60_s20/result_model_{int(r.model)}.pdb"
    dst=(f"strict_export/tier{int(r.tier)}_model{int(r.model)}"
         f"_ins{int(r.hooks_ins35)}of4_clash{int(r.n_clash)}_dimers{int(r.dimers_engaged)}of2.pdb")
    shutil.copy(src,dst)
    rows.append(dict(tier=int(r.tier), file=os.path.basename(dst), model=int(r.model),
                     hooks_inserted_3p5A=int(r.hooks_ins35), hooks_near_4p5A_old=int(r.hooks45),
                     worst_guanidinium_A=r.hook_guan_max, contacts_below_2A=int(r.n_clash),
                     worst_contact_A=r.worst_A, kora_dimers_engaged=int(r.dimers_engaged),
                     dimer_major_contacts=r.dimer_major, terminals_engaged=int(r.term_engaged),
                     dna_straight=r.dna_straight, confidence=round(r.confidence,4), iptm=round(r.iptm,4)))
man=pd.DataFrame(rows).sort_values(['tier','model']); man.to_csv('strict_export/manifest.csv', index=False)
man.to_csv('s20_strict_manifest.csv', index=False)
print(man[['tier','model','hooks_inserted_3p5A','hooks_near_4p5A_old','contacts_below_2A','worst_contact_A','kora_dimers_engaged','dimer_major_contacts']].to_string(index=False))
