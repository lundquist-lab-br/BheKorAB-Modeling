"""KorB hexamer, DS2-DS1-DS2-DS1-DS2, with 2 KorA dimers bridging to the new ends.

Built by extending the straddle tetramer by one KorB protomer at each end, onto
the free DS2 surfaces of the former terminal protomers. That extension forces
the alternation Karl asked for: the three tetramer interfaces keep their
identities and the two new ones are both DS2.

Chains, rod order = alphabetical order:
    A  rod position 0   NEW terminal
    B  rod position 1   = chain A of the tetramer
    C  rod position 2   = chain B
    D  rod position 3   = chain C
    E  rod position 4   = chain D
    F  rod position 5   NEW terminal
    G,H  KorA dimer 1   = tetramer E,F
    I,J  KorA dimer 2   = tetramer G,H
    M,N  100 bp duplex, three native trw boxes, carried from the earlier hexamer

Topology, from the extension:
    (0,1) DS2   (1,2) DS1   (2,3) DS2   (3,4) DS1   (4,5) DS2
DS1 pairs are the interior (1,2) and (3,4); both terminals are joined by DS2
only, which is what leaves their DBDs free in the first place.

KorA, two dimers, i-to-i+3 spans at Karl's instruction (25 Nov): each dimer ties
one NEW terminal protomer to one interior protomer, symmetrically.
    dimer G-H:  G46-A59 (new terminal, pos 0) + H46-D59 (pos 3)
    dimer I-J:  I46-C59 (pos 2)               + J46-F59 (new terminal, pos 5)
Interior positions 1 and 4 carry no KorA, the cost of staying at two dimers.
Restraint residues are unchanged from the tetramer: KorA 46 to KorB 59 for the
cleft contacts, 69-81 within a KorA dimer, 17-6 across DS1, 43-46 across DS2.
"""
import json
import yaml

tet = yaml.safe_load(open('boltz_korab_tet_straddle60.yaml'))
hexa = yaml.safe_load(open('boltz_korab_hexamer_100bp.yaml'))

tc = {s['protein']['id']: s['protein']['sequence'] for s in tet['sequences'] if 'protein' in s}
KORB, KORA = tc['A'], tc['E']
assert len(KORB) == 89 and len(KORA) == 97

hd = {s['dna']['id']: s['dna']['sequence'] for s in hexa['sequences'] if 'dna' in s}
top, bot = hd['M'], hd['N']
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
BOX = 'ATCAAAATTGAAATAATGAT'
assert len(top) == 100 and bot == ''.join(comp[c] for c in reversed(top))
assert top.count(BOX) == 3, top.count(BOX)

MD = tet['constraints'][0]['contact']['max_distance']
assert MD == 6.0

# ---- rod interfaces, alternating, from the extension
DS2 = [('A', 'B'), ('C', 'D'), ('E', 'F')]
DS1 = [('B', 'C'), ('D', 'E')]
R = []
order = ['A', 'B', 'C', 'D', 'E', 'F']
for i in range(5):
    a, b = order[i], order[i + 1]
    if (a, b) in DS1:
        R.append((a, 17, b, 6))
    else:
        R.append((a, 43, b, 46))
# the alternation must read DS2-DS1-DS2-DS1-DS2
topo = ['DS1' if (order[i], order[i + 1]) in DS1 else 'DS2' for i in range(5)]
assert topo == ['DS2', 'DS1', 'DS2', 'DS1', 'DS2'], topo
# every protomer uses each surface at most once
for c in order:
    assert sum(1 for r in R if (r[0] == c and r[1] == 17) or (r[2] == c and r[3] == 6)) <= 1
    assert sum(1 for r in R if (r[0] == c and r[1] == 43) or (r[2] == c and r[3] == 46)) <= 1

# ---- KorA
CLEFT = [('G', 46, 'A', 59), ('H', 46, 'D', 59), ('I', 46, 'C', 59), ('J', 46, 'F', 59)]
DIMER = [('G', 69, 'H', 81), ('I', 69, 'J', 81)]
R += CLEFT + DIMER

pos = {c: i for i, c in enumerate(order)}
spans = {'GH': sorted(pos[r[2]] for r in CLEFT if r[0] in 'GH'),
         'IJ': sorted(pos[r[2]] for r in CLEFT if r[0] in 'IJ')}
assert spans['GH'] == [0, 3] and spans['IJ'] == [2, 5], spans
# each dimer reaches exactly one new terminal
assert sum(1 for r in CLEFT if r[2] in ('A', 'F')) == 2
assert len(R) == 11

# ---- Boltz YAML
L = ['# KorB6 + KorA4 hexamer on 100 bp: DS2-DS1-DS2-DS1-DS2 alternation enforced',
     '# rod order A-B-C-D-E-F (positions 0-5); A and F are the new terminal protomers',
     '# B-C-D-E are the former tetramer chains A-B-C-D',
     '# 2 KorA dimers, G-H spanning positions 0 and 3, I-J spanning 2 and 5',
     '# 11 restraints, max_distance 6.0, force true; DNA unrestrained',
     'version: 1', 'sequences:']
for cid in order:
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORB]
for cid in ['G', 'H', 'I', 'J']:
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORA]
L += ['  - dna:', '      id: M', '      sequence: %s' % top,
      '  - dna:', '      id: N', '      sequence: %s' % bot, 'constraints:']
for a, ra, b, rb in R:
    L += ['  - contact:', '      token1: [%s, %d]' % (a, ra),
          '      token2: [%s, %d]' % (b, rb), '      max_distance: %.1f' % MD, '      force: true']
open('boltz_korab_hex_alt100.yaml', 'w').write('\n'.join(L) + '\n')

y = yaml.safe_load(open('boltz_korab_hex_alt100.yaml'))
assert len(y['sequences']) == 12 and len(y['constraints']) == 11
nb = sum(1 for s in y['sequences'] if 'protein' in s and len(s['protein']['sequence']) == 89)
na = sum(1 for s in y['sequences'] if 'protein' in s and len(s['protein']['sequence']) == 97)
assert (nb, na) == (6, 4), (nb, na)

chai = dict(inputFormat='sequence', proteins=[KORB] * 6 + [KORA] * 4, dnas=[top, bot],
            contactRestraints=[dict(chainA=a, chainB=b, res_idxA=ra, res_idxB=rb) for a, ra, b, rb in R],
            restraintsMinDistance=0, restraintsMaxDistance=MD,
            useMSA=True, numRecycles=5, numSamples=5, runIpsae=True)
json.dump(chai, open('chai_korab_hex_alt100.json', 'w'), indent=1)

role = {}
for i in range(5):
    role[(order[i], order[i + 1])] = '%s interface, positions %d-%d' % (topo[i], i, i + 1)
print('%-4s %-12s %s' % ('#', 'restraint', 'role'))
for i, r in enumerate(R, 1):
    key = (r[0], r[2])
    if key in role:
        d = role[key]
    elif r in CLEFT:
        d = 'KorA %s -> rod position %d%s' % (r[0], pos[r[2]], ' (NEW terminal)' if r[2] in ('A', 'F') else '')
    else:
        d = 'KorA dimer %s-%s' % (r[0], r[2])
    print('%-4d %-12s %s' % (i, '%s%d-%s%d' % r, d))
print('\ntopology:  %s' % '-'.join(topo))
print('DS1 pairs: positions (1,2) and (3,4)')
print('KorA spans: dimer G-H %s, dimer I-J %s' % (spans['GH'], spans['IJ']))
print('no KorA on positions: %s' % [p for p in range(6) if p not in spans['GH'] + spans['IJ']])
print('chains %d (6 KorB + 4 KorA + 2 DNA), residues %d aa + %d nt, restraints %d'
      % (len(y['sequences']), 6 * 89 + 4 * 97, 2 * len(top), len(R)))
