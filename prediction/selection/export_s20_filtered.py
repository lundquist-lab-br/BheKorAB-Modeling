"""First export of the free-terminal tetramer ensemble.

Keeps models with all four AT-hooks within 4.5 A of the minor groove, no
backbone-backbone clash and a valid open rod, ranks them by engaged terminal
positions then DNA straightness, and copies them out with the metrics in the
filename. Writes s20_export/ and s20_filtered_manifest.csv.

Superseded by `export_s20_strict.py`: the 4.5 A any-atom criterion can be met by
a backbone atom while the arginine points away.
"""
import pandas as pd, shutil, os
s20 = pd.read_csv('s20_screen.csv')
sel = s20[(s20.hooks45==4) & (s20.hard_clash==0) & (s20.rod_valid==1)].copy()
sel = sel.sort_values(['term_engaged','dna_straight'], ascending=[False,False]).reset_index(drop=True)
os.makedirs('s20_export', exist_ok=True)
rows=[]
for i, r in sel.iterrows():
    src=f"ens/korab_tet_strfree60_s20/result_model_{int(r.model)}.pdb"
    dst=f"s20_export/rank{i+1:02d}_strfree_model{int(r.model)}_hooks4_clash0_term{int(r.term_engaged)}.pdb"
    assert os.path.exists(src); shutil.copy(src,dst)
    rows.append(dict(rank=i+1, file=os.path.basename(dst), model=int(r.model),
                     hooks45=4, hard_clash=0, rod_valid=1, topology=r.topology,
                     term_engaged=int(r.term_engaged), int_engaged=int(r.int_engaged),
                     pairing=r.pairing, dna_straight=r.dna_straight, kora_major=int(r.kora_major),
                     confidence=round(r.confidence,4), iptm=round(r.iptm,4), plddt=r.plddt))
man=pd.DataFrame(rows); man.to_csv('s20_export/manifest.csv', index=False)
man.to_csv('s20_filtered_manifest.csv', index=False)
print(man[['rank','file','term_engaged','dna_straight','kora_major','confidence']].to_string(index=False))
