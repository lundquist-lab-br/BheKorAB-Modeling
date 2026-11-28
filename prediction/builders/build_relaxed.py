"""Relaxed 9-restraint tetramer on 60 bp, for Boltz and Chai.

Chains A-D KorB, E-H KorA, I/J DNA. KorA dimers E-F and G-H.
9 restraints, max_distance 6.0:
  DS1  A17-B6, C17-D6
  DS2  B43-C46                (the I43-L46 pair Karl wants enforced)
  cleft E46-A59, F46-B59, G46-C59, H46-D59
  KorA E69-F81, G69-H81
"""
import re
import yaml

KORB = 'MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT'
KORA = 'MIEQNSVDIAFNQKAAREITVVMRSEREWYFTFVADDPITGKPNEYTLLTQRGKLRTWADPKYLFKFLHERGVTYGKFNLNQDKKNETIQYASSNSS'
assert len(KORB) == 89 and len(KORA) == 97

seq = ''.join(l.strip() for l in open('bhe_genome.fa') if not l.startswith('>')).upper()
start, flank = 1812147, 20
top = seq[start - 1 - flank: start - 1 + 20 + flank]
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
bot = ''.join(comp[c] for c in reversed(top))
assert len(top) == 60 and seq[start - 1:start + 19] == 'ATCAAAATTGAAATAATGAT'

MD = 6.0
# (chainA, resA, chainB, resB)
R = [('A', 17, 'B', 6), ('C', 17, 'D', 6),          # DS1
     ('B', 43, 'C', 46),                             # DS2 I43-L46
     ('E', 46, 'A', 59), ('F', 46, 'B', 59),         # cleft
     ('G', 46, 'C', 59), ('H', 46, 'D', 59),
     ('E', 69, 'F', 81), ('G', 69, 'H', 81)]         # KorA dimer

# ---- Boltz YAML
L = ['# Relaxed 9-restraint KorB4+KorA4 tetramer on 60 bp native trw operator',
     '# BX897699.1:%d-%d, 20 bp box + 20 bp genomic flank each side' % (start - flank, start + 19 + flank),
     '# one restraint per domain interface, max_distance 6.0; DS2 I43-L46 enforced',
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
open('boltz_korab_tet_relaxed60.yaml', 'w').write('\n'.join(L) + '\n')

# validate Boltz YAML round-trips and has 9 constraints
y = yaml.safe_load(open('boltz_korab_tet_relaxed60.yaml'))
nc = sum('contact' in c for c in y['constraints'])
print('Boltz: %d chains, %d constraints, DNA %d bp' % (len(y['sequences']), nc, len(top)))

# ---- Chai contactRestraints block (global min/max distance)
chai = dict(
    inputFormat='sequence',
    proteins=[KORB, KORB, KORB, KORB, KORA, KORA, KORA, KORA],
    dnas=[top, bot],
    contactRestraints=[dict(chainA=a, chainB=b, res_idxA=ra, res_idxB=rb) for a, ra, b, rb in R],
    restraintsMinDistance=0, restraintsMaxDistance=MD,
    useMSA=True, numRecycles=5, numSamples=5, runIpsae=True)
import json
json.dump(chai, open('chai_korab_tet_relaxed60.json', 'w'), indent=1)
print('Chai: %d proteins, %d dnas, %d contactRestraints, maxDist %.1f'
      % (len(chai['proteins']), len(chai['dnas']), len(chai['contactRestraints']), MD))
print('chain order for Chai: A-D KorB, E-H KorA, then DNA I/J (same as Boltz)')
print('\ntop', top)
