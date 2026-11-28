"""Stage the hexamer models with 4 or 6 AT-hooks in the minor groove."""
import os, shutil
import pandas as pd

SRC = 'ens/korab_hexamer_90/predictions/result'
OUT = 'hexamer_RGR_engaged'
os.makedirs(OUT, exist_ok=True)

h = pd.read_csv('korab_hexamer_90_check.csv')
sel = h[h.rgr_engaged >= 4].sort_values(['rgr_engaged', 'confidence_score'], ascending=[False, False])
rows = []
for _, r in sel.iterrows():
    src = os.path.join(SRC, 'result_model_%d.pdb' % int(r.model))
    if not os.path.exists(src):
        print('MISSING', src); continue
    name = 'hex_rgr%d_model%03d_conf%.3f_straight%.3f.pdb' % (
        int(r.rgr_engaged), int(r.model), r.confidence_score, r.dna_straight)
    shutil.copy(src, os.path.join(OUT, name))
    rows.append(dict(filename=name, model=int(r.model), hooks_in_minor_groove=int(r.rgr_engaged),
                     topology=r.topology, clefts_occupied=int(r.clefts_occupied),
                     constraints_satisfied='%d/46' % int(r.constraints_satisfied),
                     constraint_dist_max_A=r.constraint_dist_max,
                     dna_straightness=r.dna_straight, helix_tilt_max_deg=r.tilt_max,
                     clashes_under_2A=int(r.clash20), worst_contact_A=r.worst_A,
                     plddt=r.plddt_prot, confidence=round(r.confidence_score, 3),
                     iptm=round(r.iptm, 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
print('staged %d models' % len(df))
print(df[['filename', 'hooks_in_minor_groove', 'topology', 'constraints_satisfied',
          'dna_straightness', 'clashes_under_2A', 'worst_contact_A', 'confidence']].to_string(index=False))
