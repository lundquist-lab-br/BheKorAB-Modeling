"""Export of the tetramer models that reach the ensemble's ceiling of three clean hooks.

Reads the region-weighted screen (final_screen.csv), requires a valid rod, three
clean hooks, no clash in the hook region and at least one engaged KorA dimer,
and ranks on engaged dimers, then clashes elsewhere, then DNA straightness.
Writes tet_final/ and tet_final_manifest.csv.
"""
import pandas as pd, shutil, os
df = pd.read_csv('final_screen.csv')
src = {'tet_strfree':'ens/korab_tet_strfree60_s20','hex_b1':'ens/korab_hex_alt100_b1','hex_b2':'ens/korab_hex_alt100_b2'}

# tetramer: ceiling is 3/4 clean hooks; require hook-region clash-free and >=1 engaged dimer
t = df[(df.arm=='tet_strfree')&(df.rod_valid==1)&(df.hooks_clean==3)&
       (df.hook_clash_2p2==0)&(df.dimers_engaged>=1)].sort_values(
       ['dimers_engaged','other_clash_2p0','dna_straight'], ascending=[False,True,False])
os.makedirs('tet_final', exist_ok=True)
for f in os.listdir('tet_final'): os.remove('tet_final/'+f)
rows=[]
for i,(_,r) in enumerate(t.iterrows(),1):
    dst=f"tet_final/rank{i:02d}_model{int(r.model)}_clean{int(r.hooks_clean)}of4_dimers{int(r.dimers_engaged)}of2.pdb"
    shutil.copy(f"{src[r.arm]}/result_model_{int(r.model)}.pdb", dst)
    rows.append(dict(rank=i, file=os.path.basename(dst), model=int(r.model),
        hooks_inserted=int(r.hooks_inserted), hooks_clean=int(r.hooks_clean),
        hooks_crossing_major=int(r.hooks_crossing), hook_major_per_chain=r.hook_major_per_chain,
        hook_clashes_2p2=int(r.hook_clash_2p2), other_clashes_2p0=int(r.other_clash_2p0),
        kora_dimers_engaged=int(r.dimers_engaged), dimer_major=r.dimer_major,
        dna_straight=r.dna_straight, confidence=round(r.confidence,4), iptm=round(r.iptm,4)))
pd.DataFrame(rows).to_csv('tet_final/manifest.csv', index=False)
pd.DataFrame(rows).to_csv('tet_final_manifest.csv', index=False)
print('tetramer exported: %d' % len(rows))
print(pd.DataFrame(rows)[['rank','model','hooks_clean','hook_major_per_chain','other_clashes_2p0','kora_dimers_engaged','dna_straight','confidence']].to_string(index=False))
