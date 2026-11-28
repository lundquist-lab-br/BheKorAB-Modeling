"""Straddle-restraint KorB4 + KorA4 tetramer on 60 bp, for Boltz and Chai.

Same 9 restraints and max_distance as the relaxed60 build, with ONE change:
the four cleft restraints now pair each KorA dimer across an i -> i+2 span
instead of within a single DS1 pair.

Rod positions A=0, B=1, C=2, D=3; DS1 pairs (0,1) and (2,3); DS2 junction (1,2).
  cis      (old): E46-A59, F46-B59, G46-C59, H46-D59  -> dimer E-F on 0-1, G-H on 2-3
  straddle (new): E46-A59, F46-C59, G46-B59, H46-D59  -> dimer E-F on 0-2, G-H on 1-3

DS1, DS2 and KorA-dimer restraints are untouched.
DNA is carried over verbatim from boltz_korab_tet_relaxed60.yaml (same 60 bp
native trw operator, BX897699.1:1812127-1812186) and re-checked here.
"""
import json
import yaml

old = yaml.safe_load(open('boltz_korab_tet_relaxed60.yaml'))
chains = {s['protein']['id']: s['protein']['sequence'] for s in old['sequences'] if 'protein' in s}
dna = {s['dna']['id']: s['dna']['sequence'] for s in old['sequences'] if 'dna' in s}
KORB, KORA = chains['A'], chains['E']
top, bot = dna['I'], dna['J']

# carried-over inputs must be what we think they are
assert len(KORB) == 89 and len(KORA) == 97
assert all(chains[c] == KORB for c in 'ABCD') and all(chains[c] == KORA for c in 'EFGH')
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
assert len(top) == 60 and bot == ''.join(comp[c] for c in reversed(top))
assert top[20:40] == 'ATCAAAATTGAAATAATGAT'          # 20 bp kor box, 20 bp flank each side

MD = 6.0
R = [('A', 17, 'B', 6), ('C', 17, 'D', 6),           # DS1
     ('B', 43, 'C', 46),                              # DS2 I43-L46
     ('E', 46, 'A', 59), ('F', 46, 'C', 59),          # cleft, straddle 0-2
     ('G', 46, 'B', 59), ('H', 46, 'D', 59),          # cleft, straddle 1-3
     ('E', 69, 'F', 81), ('G', 69, 'H', 81)]          # KorA dimer

# the restraint set must differ from the old one in exactly the four cleft rows
old_R = [(c['contact']['token1'][0], c['contact']['token1'][1],
          c['contact']['token2'][0], c['contact']['token2'][1]) for c in old['constraints']]
assert len(R) == len(old_R) == 9
changed = [i for i in range(9) if R[i] != old_R[i]]
assert changed == [4, 5], (changed, [(old_R[i], R[i]) for i in changed])

# ---- Boltz YAML
L = ['# Straddle-restraint KorB4+KorA4 tetramer on 60 bp native trw operator',
     '# BX897699.1:1812127-1812186, 20 bp box + 20 bp genomic flank each side',
     '# 9 restraints, max_distance 6.0; DS2 I43-L46 enforced',
     '# cleft restraints pair each KorA dimer across i -> i+2: E-F on rod positions 0-2, G-H on 1-3',
     'version: 1', 'sequences:']
for cid in 'ABCD':
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORB]
for cid in 'EFGH':
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORA]
L += ['  - dna:', '      id: I', '      sequence: %s' % top,
      '  - dna:', '      id: J', '      sequence: %s' % bot, 'constraints:']
for a, ra, b, rb in R:
    L += ['  - contact:', '      token1: [%s, %d]' % (a, ra),
          '      token2: [%s, %d]' % (b, rb), '      max_distance: %.1f' % MD, '      force: true']
open('boltz_korab_tet_straddle60.yaml', 'w').write('\n'.join(L) + '\n')

y = yaml.safe_load(open('boltz_korab_tet_straddle60.yaml'))
nc = sum('contact' in c for c in y['constraints'])
assert len(y['sequences']) == 10 and nc == 9

# ---- Chai contactRestraints block (global min/max distance)
chai = dict(inputFormat='sequence',
            proteins=[KORB] * 4 + [KORA] * 4, dnas=[top, bot],
            contactRestraints=[dict(chainA=a, chainB=b, res_idxA=ra, res_idxB=rb) for a, ra, b, rb in R],
            restraintsMinDistance=0, restraintsMaxDistance=MD,
            useMSA=True, numRecycles=5, numSamples=5, runIpsae=True)
json.dump(chai, open('chai_korab_tet_straddle60.json', 'w'), indent=1)

label = {'A': 0, 'B': 1, 'C': 2, 'D': 3}
print('%-5s %-18s %s' % ('#', 'restraint', 'role'))
roles = ['DS1 pair 0-1', 'DS1 pair 2-3', 'DS2 junction 1-2',
         'cleft', 'cleft', 'cleft', 'cleft', 'KorA dimer E-F', 'KorA dimer G-H']
for i, ((a, ra, b, rb), role) in enumerate(zip(R, roles), 1):
    mark = '  <-- CHANGED' if (i - 1) in changed else ''
    span = ' (rod pos %d)' % label[b] if role == 'cleft' else ''
    print('%-5d %-18s %s%s%s' % (i, '%s%d-%s%d' % (a, ra, b, rb), role, span, mark))
print('\nKorA dimer E-F spans rod positions %d and %d' % (label[R[3][2]], label[R[4][2]]))
print('KorA dimer G-H spans rod positions %d and %d' % (label[R[5][2]], label[R[6][2]]))
print('Boltz: %d chains, %d constraints, DNA %d bp' % (len(y['sequences']), nc, len(top)))
