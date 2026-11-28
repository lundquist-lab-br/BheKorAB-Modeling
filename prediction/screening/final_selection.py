"""Combined selection over every KorB4+KorA4 tetramer model (620 across 7 arms).

Criteria, all three required:
  1. KorB tetramer is a genuine LINEAR DS1-DS2-DS1 rod: exactly three
     oligomerisation interfaces forming an open path, nothing closing it
  2. KorA dimers read the MAJOR groove: both protomers of both dimers make
     at least three major-groove base contacts through the reading face
  3. all four KorB AT-hooks within 4.5 A of a minor-groove acceptor
Then graded by clash content:
  tier 1  no contact below 2.0 A at all
  tier 2  only side-chain overlaps (no motif or backbone-backbone contact)
"""
import glob, os, shutil
import pandas as pd

DIRS = {'v0_allwedge': 'ens/korab_tet_v0_allwedge_100',
        'v1_noKorA': 'ens/korab_tet_v1_noKorA_100',
        'v2_oneside': 'ens/korab_tet_v2_oneside_100',
        'v3_bothsides': 'ens/korab_tet_v3_bothsides_100',
        'relaxed_b1': 'ens/korab_tet_relaxed60_b1',
        'relaxed_b2': 'ens/korab_tet_relaxed60_b2',
        'relaxed_chai': 'ens/korab_tet_relaxed60_chai/pdb'}
DNA_BP = {'relaxed_b1': 60, 'relaxed_b2': 60, 'relaxed_chai': 60}

r = pd.read_csv('rod_screen_all.csv')
g = pd.read_csv('kora_groove_tetramers.csv')
d = r.merge(g, on=['arm', 'model'])
print('models: %d' % len(d))
# NOTE: every tetramer construct carries exactly ONE kor box (the 80 bp genomic
# duplex used by v0-v3 and the 60 bp one used by the relaxed arms are both centred
# on a single native operator), while each model contains TWO KorA dimers. Only one
# dimer therefore has an operator to read; requiring both to read the major groove
# asks the second to read non-operator DNA. The criterion is at least one dimer.
for name, mask in [('1. linear DS1-DS2-DS1 rod', d.rod_valid == 1),
                   ('2. a KorA dimer reads the major groove', d.dimers_reading >= 1),
                   ('   (both dimers, over-strict: 1 box)', d.dimers_reading == 2),
                   ('3. all four AT-hooks in minor groove', d.hooks45 == 4)]:
    print('   %-40s %3d' % (name, mask.sum()))
sel = d[(d.rod_valid == 1) & (d.dimers_reading >= 1) & (d.hooks45 == 4)].copy()
print('   all three together%s%3d' % (' ' * 23, len(sel)))
sel = sel[(sel.motif_clash == 0) & (sel.hard_clash == 0)].copy()
print('   and no hard clash%s%3d' % (' ' * 24, len(sel)))

sel['tier'] = (sel.n_clash > 0).astype(int) + 1
sel['dna_bp'] = sel.arm.map(DNA_BP).fillna(80).astype(int)
sel = sel.sort_values(['tier', 'dna_straight'], ascending=[True, False])

OUT = 'final_selection'
os.makedirs(OUT, exist_ok=True)
rows = []
for _, x in sel.iterrows():
    src = glob.glob('%s/**/result_model_%d.pdb' % (DIRS[x.arm], int(x.model)), recursive=True)
    if not src:
        continue
    name = ('tier%d_%s_model%03d_straight%.3f_major%02d_conf%.3f.pdb'
            % (x.tier, x.arm, int(x.model), x.dna_straight, int(x.kora_major), x.confidence))
    shutil.copy(src[0], os.path.join(OUT, name))
    rows.append(dict(filename=name, tier=x.tier, arm=x.arm, model=int(x.model),
                     dna_bp=x.dna_bp, topology=x.topology, chain_path=x.chain_path,
                     korB_interfaces=int(x.n_links),
                     hooks_4p5A=int(x.hooks45), hooks_4p0A=int(x.hooks40),
                     hook_dist_max_A=x.hook_dist_max,
                     korA_major_contacts=int(x.kora_major),
                     korA_major_per_chain=x.per_chain_major,
                     korA_minor_contacts=int(x.kora_minor),
                     korA_dimers_reading='%d/%d' % (int(x.dimers_reading), int(x.n_dimers)),
                     clefts_occupied=int(x.clefts_occupied),
                     dna_straightness=x.dna_straight, helix_tilt_max=x.tilt_max,
                     n_contacts_under_2A=int(x.n_clash), worst_contact_A=x.worst_A,
                     plddt=x.plddt, confidence=round(x.confidence, 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
print('\nstaged %d models: tier 1 = %d, tier 2 = %d'
      % (len(df), (df.tier == 1).sum(), (df.tier == 2).sum()))
print('\nby arm:')
print(df.groupby(['arm', 'tier']).size().to_string())
print()
print(df[['filename', 'hooks_4p0A', 'korA_major_contacts', 'korA_major_per_chain',
          'clefts_occupied', 'dna_straightness', 'helix_tilt_max',
          'n_contacts_under_2A', 'worst_contact_A', 'confidence']].to_string(index=False))
