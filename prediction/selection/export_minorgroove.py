"""Sanity-check the hexamer DNA geometry, then stage every model in which ALL
AT-hooks are in the minor groove and no atom pair is closer than 2.0 A.
"""
import os, glob, shutil
import numpy as np
import pandas as pd

ARMS = [('v0_allwedge', 'check_tet_v0_allwedge.csv', 'ens/korab_tet_v0_allwedge_100', 4),
        ('v1_noKorA', 'check_tet_v1_noKorA.csv', 'ens/korab_tet_v1_noKorA_100', 4),
        ('v2_oneside', 'check_tet_v2_oneside.csv', 'ens/korab_tet_v2_oneside_100', 4),
        ('v3_bothsides', 'check_tet_v3_bothsides.csv', 'ens/korab_tet_v3_bothsides_100', 4),
        ('hex_100bp', 'check_hex_100bp.csv', 'ens/korab_hexamer_100bp_50', 6)]

# --- sanity check: direct end-to-end measurement on three hexamer models
print('hexamer 100 bp DNA geometry, measured directly:')
for m in (0, 15, 30):
    p = glob.glob('ens/korab_hexamer_100bp_50/**/result_model_%d.pdb' % m, recursive=True)
    if not p:
        continue
    P = {}
    for l in open(p[0]):
        if l.startswith('ATOM  ') and l[17:20].strip() in ('DA', 'DG', 'DT', 'DC') and l[12:16].strip() == "P":
            P.setdefault(l[21], []).append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    for c, v in P.items():
        a = np.array(v)
        e2e = float(np.linalg.norm(a[-1] - a[0]))
        contour = float(np.linalg.norm(np.diff(a, axis=0), axis=1).sum())
        print('  model %-3d chain %s  %d P atoms | end-to-end %6.1f A | contour %6.1f A | ideal %6.1f A'
              % (m, c, len(a), e2e, contour, 3.34 * (len(a) - 1)))

# --- export fully engaged, clash-free models
OUT = 'minorgroove_filtered'
os.makedirs(OUT, exist_ok=True)
rows = []
for arm, f, d, nb in ARMS:
    t = pd.read_csv(f)
    sel = t[(t.rgr_engaged == nb) & (t.clash20 == 0)].sort_values('confidence_score', ascending=False)
    for _, r in sel.iterrows():
        src = glob.glob(os.path.join(d, '**', 'result_model_%d.pdb' % int(r.model)), recursive=True)
        if not src:
            continue
        name = '%s_model%03d_hooks%d_conf%.3f_straight%.3f.pdb' % (
            arm, int(r.model), int(r.rgr_engaged), r.confidence_score, r.dna_straight)
        shutil.copy(src[0], os.path.join(OUT, name))
        rows.append(dict(filename=name, arm=arm, model=int(r.model),
                         hooks_in_minor_groove='%d/%d' % (int(r.rgr_engaged), nb),
                         topology=r.topology, clefts_occupied=int(r.clefts_occupied),
                         constraints='%d/%d' % (r.constraints_satisfied, r.constraints_total),
                         dna_straightness=r.dna_straight, helix_tilt_max=r.tilt_max,
                         worst_contact_A=r.worst_A, plddt=r.plddt_prot,
                         confidence=round(r.confidence_score, 3), iptm=round(r.iptm, 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
print('\nstaged %d models with every AT-hook in the minor groove and no sub-2 A contact' % len(df))
print(df[['filename', 'arm', 'topology', 'clefts_occupied', 'dna_straightness',
          'helix_tilt_max', 'confidence']].to_string(index=False))
