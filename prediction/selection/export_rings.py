"""Stage the closed-ring KorB4 assemblies and check their chemistry.

A closed ring is only chemically consistent if the interfaces ALTERNATE
DS1-DS2-DS1-DS2: each protomer has one DS1 surface (residues 1-24) and one DS2
surface (25-48), so each may be used exactly once. A ring reported as
DS1-DS1-DS1-DS1 would require a protomer to use its DS1 surface twice and is
therefore a misclassification, flagged here rather than staged.

For each alternating ring the per-interface residue usage is printed so the
surfaces can be checked directly.
"""
import glob, os, re, shutil, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
DIRS = {'v0_allwedge': 'ens/korab_tet_v0_allwedge_100',
        'relaxed_b1': 'ens/korab_tet_relaxed60_b1',
        'relaxed_b2': 'ens/korab_tet_relaxed60_b2'}
OUT = 'closed_rings'
os.makedirs(OUT, exist_ok=True)

a = pd.read_csv('architecture_classes.csv')
r = pd.read_csv('rod_screen_all.csv')
m = a.merge(r, on=['arm', 'model'], suffixes=('', '_r'))
rings = m[m.arch_strong.str.startswith('closed ring')].copy()
alt = rings[rings.alternating == 1]
bad = rings[rings.alternating == 0]
print('closed rings: %d total, %d alternating (chemically consistent), %d reported DS1x4 (suspect)'
      % (len(rings), len(alt), len(bad)))
print('suspect models (not staged): %s'
      % ', '.join('%s/%d' % (r_.arm, r_.model) for _, r_ in bad.iterrows()))

def surfaces(path):
    ch = []; ri = []; rn = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    korb = [c for c in dict.fromkeys(ch) if not isd[ch == c].any() and ri[ch == c].max() == 89]
    T = {c: cKDTree(xyz[ch == c]) for c in korb}
    R = {c: ri[ch == c] for c in korb}
    out = []
    for x, y in itertools.combinations(korb, 2):
        ra = set(); rb = set()
        for k, js in enumerate(T[x].query_ball_tree(T[y], 4.5)):
            if js:
                ra.add(int(R[x][k]))
                for jj in js:
                    rb.add(int(R[y][jj]))
        core_a = sorted(v for v in ra if v <= 48); core_b = sorted(v for v in rb if v <= 48)
        if len(core_a) + len(core_b) >= 8:
            out.append((x, y, core_a, core_b))
    return out

rows = []
for _, r_ in alt.sort_values('dna_straight', ascending=False).iterrows():
    src = glob.glob('%s/**/result_model_%d.pdb' % (DIRS[r_.arm], int(r_.model)), recursive=True)
    if not src:
        continue
    name = ('ring_%s_model%03d_hooks%d_straight%.3f_clash%d.pdb'
            % (r_.arm, int(r_.model), int(r_.hooks45), r_.dna_straight, int(r_.n_clash)))
    shutil.copy(src[0], os.path.join(OUT, name))
    rows.append(dict(filename=name, arm=r_.arm, model=int(r_.model),
                     ring=r_.arch_strong, hooks_4p5A=int(r_.hooks45),
                     clefts_occupied=int(r_.clefts_occupied),
                     dna_straightness=r_.dna_straight, helix_tilt_max=r_.tilt_max,
                     n_contacts_under_2A=int(r_.n_clash), hard_clash=int(r_.hard_clash),
                     motif_clash=int(r_.motif_clash), worst_contact_A=r_.worst_A,
                     interface_sizes=r_.link_sizes, plddt=r_.plddt,
                     confidence=round(r_.confidence, 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'models_summary.csv'), index=False)
print('\nstaged %d alternating closed rings' % len(df))
print(df[['filename', 'hooks_4p5A', 'clefts_occupied', 'dna_straightness', 'helix_tilt_max',
          'n_contacts_under_2A', 'hard_clash', 'interface_sizes', 'confidence']].to_string(index=False))

best = df.iloc[0]
p = glob.glob('%s/**/result_model_%d.pdb' % (DIRS[best.arm], int(best.model)), recursive=True)[0]
print('\ninterface surfaces of %s (oligomerisation residues only):' % best.filename)
for x, y, ca, cb in surfaces(p):
    dom = lambda s: 'DS1' if max(s) <= 24 else ('DS2' if min(s) >= 25 else 'mixed')
    print('   %s-%s  %s uses %s %s | %s uses %s %s' % (x, y, x, dom(ca), ca, y, dom(cb), cb))
