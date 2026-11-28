"""Straddle tetramer with the terminal cleft restraints removed.

Derived from boltz_korab_tet_straddle60.yaml by deleting the two cleft
restraints that tie KorA to the TERMINAL rod positions (chains A and D):

    dropped:  E46-A59   (KorA protomer E -> rod position 0)
              H46-D59   (KorA protomer H -> rod position 3)

Everything else is byte-identical: DS1 (A17-B6, C17-D6), DS2 (B43-C46), the two
interior cleft restraints (F46-C59, G46-B59), both KorA dimer restraints
(E69-F81, G69-H81), max_distance 6.0, force true, same 60 bp duplex.

Consequence worth stating: KorA protomers E and H now have no restraint to the
rod at all; each is tethered only to its dimer partner. The straddle span is
imposed through F->C and G->B alone, so E and H are free to seat themselves,
to sit elsewhere, or not to engage.
"""
import json
import yaml

old = yaml.safe_load(open('boltz_korab_tet_straddle60.yaml'))
chains = {s['protein']['id']: s['protein']['sequence'] for s in old['sequences'] if 'protein' in s}
dna = {s['dna']['id']: s['dna']['sequence'] for s in old['sequences'] if 'dna' in s}
KORB, KORA = chains['A'], chains['E']
top, bot = dna['I'], dna['J']

assert len(KORB) == 89 and len(KORA) == 97
assert all(chains[c] == KORB for c in 'ABCD') and all(chains[c] == KORA for c in 'EFGH')
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
assert len(top) == 60 and bot == ''.join(comp[c] for c in reversed(top))
assert top[20:40] == 'ATCAAAATTGAAATAATGAT'

old_R = [(c['contact']['token1'][0], c['contact']['token1'][1],
          c['contact']['token2'][0], c['contact']['token2'][1]) for c in old['constraints']]
MD = old['constraints'][0]['contact']['max_distance']
assert MD == 6.0 and len(old_R) == 9

DROP = [('E', 46, 'A', 59), ('H', 46, 'D', 59)]
R = [r for r in old_R if r not in DROP]
# exactly the two terminal cleft restraints go, order of the rest preserved
assert len(R) == 7 and [r for r in old_R if r in DROP] == DROP
assert all(r in old_R for r in R) and R == [r for r in old_R if r not in DROP]
# no remaining restraint touches chain A or D except the DS1 pair restraints
touch_AD = [r for r in R if 'A' in (r[0], r[2]) or 'D' in (r[0], r[2])]
assert touch_AD == [('A', 17, 'B', 6), ('C', 17, 'D', 6)], touch_AD

L = ['# Straddle KorB4+KorA4 tetramer on 60 bp, TERMINAL cleft restraints removed',
     '# BX897699.1:1812127-1812186, 20 bp box + 20 bp genomic flank each side',
     '# 7 restraints, max_distance 6.0; DS2 I43-L46 enforced',
     '# cleft restraints kept only on the interior positions (F->C, G->B);',
     '# KorA protomers E and H are unrestrained to the rod',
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
open('boltz_korab_tet_strfree60.yaml', 'w').write('\n'.join(L) + '\n')

y = yaml.safe_load(open('boltz_korab_tet_strfree60.yaml'))
assert len(y['sequences']) == 10 and len(y['constraints']) == 7

chai = dict(inputFormat='sequence', proteins=[KORB] * 4 + [KORA] * 4, dnas=[top, bot],
            contactRestraints=[dict(chainA=a, chainB=b, res_idxA=ra, res_idxB=rb) for a, ra, b, rb in R],
            restraintsMinDistance=0, restraintsMaxDistance=MD,
            useMSA=True, numRecycles=5, numSamples=5, runIpsae=True)
json.dump(chai, open('chai_korab_tet_strfree60.json', 'w'), indent=1)

pos = {'A': 0, 'B': 1, 'C': 2, 'D': 3}
roles = {('A',17,'B',6):'DS1 pair 0-1', ('C',17,'D',6):'DS1 pair 2-3',
         ('B',43,'C',46):'DS2 junction 1-2', ('F',46,'C',59):'cleft, rod pos 2 (interior)',
         ('G',46,'B',59):'cleft, rod pos 1 (interior)', ('E',69,'F',81):'KorA dimer E-F',
         ('G',69,'H',81):'KorA dimer G-H'}
print('%-4s %-12s %s' % ('#', 'restraint', 'role'))
for i, r in enumerate(R, 1):
    print('%-4d %-12s %s' % (i, '%s%d-%s%d' % r, roles[r]))
print('\ndropped:')
for r in DROP:
    print('     %-12s cleft, rod pos %d (TERMINAL)' % ('%s%d-%s%d' % r, pos[r[2]]))
print('\nKorA protomers with no restraint to the rod: E, H')
print('constraints: %d -> %d' % (len(old_R), len(R)))
