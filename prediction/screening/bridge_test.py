"""Is a 'straddling' KorA dimer a real bridge, and are the rod ends under-coordinated?

Two questions:

A. BRIDGE INTEGRITY. A KorA dimer can only bridge two KorB protomers if its own
   dimer interface is intact. If the two KorA chains have drifted apart and each
   binds a KorB independently, the straddle is an artefact of chain labelling and
   says nothing about bridging. Measured as heavy-atom contacts between the two
   KorA chains, and specifically at the His69/Asn81 pair that defines the dimer.

B. END COORDINATION. If KorA bridges protomers two positions apart (i to i+2),
   the terminal protomers of a finite rod have no partner beyond the end, so they
   should be systematically less engaged than the interior ones. Measured as
   KorA linker contacts per rod position, in the arms where KorA is free.
"""
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NUC = ['DA', 'DG', 'DT', 'DC']
DIRS = {'v1_noKorA': 'ens/korab_tet_v1_noKorA_100',
        'v2_oneside': 'ens/korab_tet_v2_oneside_100',
        'relaxed_b1': 'ens/korab_tet_relaxed60_b1',
        'relaxed_b2': 'ens/korab_tet_relaxed60_b2'}

pair = pd.read_csv('kora_pairing.csv')
rod = pd.read_csv('rod_screen_all.csv')
paths = {(r.arm, r.model): r.chain_path for _, r in rod.iterrows()
         if isinstance(r.chain_path, str) and r.chain_path}

rows = []
pos_rows = []
for arm, d in DIRS.items():
    sub = pair[pair.arm == arm]
    for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', p).group(1))
        path = paths.get((arm, m))
        if not path or len(path.split('-')) != 4:
            continue
        pp = path.split('-')
        ch = []; ri = []; rn = []; xyz = []
        for l in open(p):
            if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
                ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); xyz = np.array(xyz, float)
        isd = np.isin(rn, NUC)
        chains = list(dict.fromkeys(ch))
        korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
        kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
        T = {c: cKDTree(xyz[ch == c]) for c in chains}
        R = {c: ri[ch == c] for c in chains}
        # A. dimer integrity
        for i in range(0, len(kora) - 1, 2):
            a1, a2 = kora[i], kora[i + 1]
            n = sum(len(js) for js in T[a1].query_ball_tree(T[a2], 4.5))
            h69 = T[a2].query_ball_point(xyz[(ch == a1) & (ri == 69)], 5.0)
            n81 = T[a2].query_ball_point(xyz[(ch == a1) & (ri == 81)], 5.0)
            core = sum(len(x) for x in h69) + sum(len(x) for x in n81)
            cls = sub[(sub.model == m) & (sub.dimer == '%s%s' % (a1, a2))]
            rows.append(dict(arm=arm, model=m, dimer='%s%s' % (a1, a2),
                             cls=cls.cls.iloc[0] if len(cls) else 'na',
                             kora_kora_contacts=n, h69_n81_contacts=core,
                             dimer_intact=int(n >= 30)))
        # B. end coordination
        for idx, c in enumerate(pp):
            link = 0
            for a in kora:
                for k, js in enumerate(T[c].query_ball_tree(T[a], 4.5)):
                    if 49 <= R[c][k] <= 60:
                        link += len(js)
            pos_rows.append(dict(arm=arm, model=m, position=idx,
                                 role='end' if idx in (0, 3) else 'middle',
                                 kora_linker_contacts=link))

df = pd.DataFrame(rows); pf = pd.DataFrame(pos_rows)
df.to_csv('bridge_integrity.csv', index=False); pf.to_csv('end_coordination.csv', index=False)

print('A. KorA DIMER INTEGRITY by arrangement (free-KorA arms)')
f = df[df.arm.isin(['v1_noKorA', 'v2_oneside']) & df.cls.isin(['cis', 'straddle'])]
print(f.groupby('cls').agg(n=('dimer', 'size'),
                           mean_korA_korA_contacts=('kora_kora_contacts', 'mean'),
                           median=('kora_kora_contacts', 'median'),
                           pct_intact=('dimer_intact', lambda s: round(100 * s.mean(), 1)),
                           mean_H69_N81=('h69_n81_contacts', 'mean')).round(1).to_string())
print('\n   restrained arms, for contrast:')
rr = df[df.arm.isin(['relaxed_b1', 'relaxed_b2'])]
print('   dimer intact in %.1f%% of %d dimers (restraint ties them)'
      % (100 * rr.dimer_intact.mean(), len(rr)))

print('\nB. KorA ENGAGEMENT BY ROD POSITION (free-KorA arms)')
pe = pf[pf.arm.isin(['v1_noKorA', 'v2_oneside'])]
print(pe.groupby('position').kora_linker_contacts.agg(['size', 'mean', 'median']).round(1).to_string())
print(pe.groupby('role').kora_linker_contacts.agg(['size', 'mean', 'median']).round(1).to_string())
from scipy.stats import mannwhitneyu
a = pe[pe.role == 'end'].kora_linker_contacts; b = pe[pe.role == 'middle'].kora_linker_contacts
print('   ends %.1f vs middle %.1f, Mann-Whitney p=%.2g' % (a.mean(), b.mean(), mannwhitneyu(a, b)[1]))
