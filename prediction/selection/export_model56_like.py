"""Stage the v0_allwedge models that match model 56: all four AT-hooks in the
minor groove, and either clash-free or carrying only side-chain overlaps that
restrained minimisation can relax.
"""
import os, glob, shutil
import pandas as pd

t = pd.read_csv('v0_clash_triage.csv')
c = pd.read_csv('check_tet_v0_allwedge.csv')
m = t.merge(c, on='model', suffixes=('_triage', ''))
use = m[m.verdict.isin(['clash-free', 'rescuable'])].copy()
use['severity'] = use.worst_A_triage.fillna(9.9)
use = use.sort_values(['severity'], ascending=False)

OUT = 'model56_like'
os.makedirs(OUT, exist_ok=True)
rows = []
for _, r in use.iterrows():
    src = glob.glob('ens/korab_tet_v0_allwedge_100/**/result_model_%d.pdb' % int(r.model), recursive=True)
    if not src:
        continue
    tag = 'clashfree' if r.verdict == 'clash-free' else 'worst%.2fA' % r.worst_A_triage
    name = 'v0_model%03d_%s_straight%.3f_conf%.3f.pdb' % (int(r.model), tag, r.dna_straight, r.confidence_score)
    shutil.copy(src[0], os.path.join(OUT, name))
    rows.append(dict(filename=name, model=int(r.model), verdict=r.verdict,
                     n_clashes=int(r.n_clashes), worst_contact_A=r.worst_A_triage,
                     clash_type='none' if r.verdict == 'clash-free' else 'side-chain only',
                     hooks_in_minor_groove='4/4', topology=r.topology,
                     clefts_occupied=int(r.clefts_occupied),
                     constraints='%d/%d' % (r.constraints_satisfied, r.constraints_total),
                     dna_straightness=r.dna_straight, helix_tilt_max=r.tilt_max,
                     plddt=r.plddt_prot, confidence=round(r.confidence_score, 3),
                     iptm=round(r.iptm, 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
print('staged %d models' % len(df))
print(df[['filename', 'verdict', 'n_clashes', 'worst_contact_A', 'topology',
          'clefts_occupied', 'dna_straightness', 'helix_tilt_max', 'confidence']].to_string(index=False))
print('\nDNA straightness across the set: median %.3f, range %.3f to %.3f'
      % (df.dna_straightness.median(), df.dna_straightness.min(), df.dna_straightness.max()))
