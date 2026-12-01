"""4 KorB + 2 KorA (ONE KorA dimer) + 60 bp, hexamer-v2 restraint scheme.

Rod A-B-C-D with DS2 at (A,B) and (C,D) and DS1 at (B,C), i.e. the established
DS2-DS1-DS2 tetramer topology. A single KorA dimer E-F straddles it.

Chain map: A-D KorB, E-F KorA, M/N DNA (M,N for DNA follows hexamer v2).

Restraint mapping, carried over from the hexamer by the same rule used there:
  - the KorA that grips a DBD through the cleft also makes the two NEW
    KorA-DBD contacts (KorB W60-KorA F33, KorB R54-KorA D37) to that DBD;
  - the NEW KorA I9 - KorB V47 pair goes to the DS2 PARTNER of that protomer,
    so each of the two peripheral DS2 dimers carries one cleft protomer and
    one V47 protomer, exactly as (A,B) and (E,F) do in the hexamer.
Giving cleft to A and D puts V47 on B and C.
"""
import yaml, json, os, sys

tet = yaml.safe_load(open(sys.argv[1]))
prot = {s['protein']['id']: s['protein']['sequence'] for s in tet['sequences'] if 'protein' in s}
dna  = {s['dna']['id']: s['dna']['sequence'] for s in tet['sequences'] if 'dna' in s}
KORB, KORA = prot['A'], prot['E']
top, bot = dna['I'], dna['J']
BOX = 'ATCAAAATTGAAATAATGAT'

assert len(KORB) == 89 and len(KORA) == 97
assert len(top) == 60 and top[20:40] == BOX
comp = {'A':'T','T':'A','G':'C','C':'G'}
assert bot == ''.join(comp[c] for c in reversed(top)), 'duplex is not a true reverse complement'
L = len(top)

KB = {c: KORB for c in 'ABCD'}
KA = {c: KORA for c in 'EF'}

def res(ch, i):
    s = KB.get(ch) or KA.get(ch)
    return s[i-1]

CLEFT   = {'E': 'A', 'F': 'D'}          # KorA -> the DBD it grips
# Karl, 30 Nov, correcting an earlier pass: ONLY the OUTER protomers of the
# rod take an I9-V47 pair.  Giving all four breaks the system.  Each KorA
# therefore makes all of its KorB contacts to the single outer DBD it grips,
# and the inner protomers B and C carry no KorA restraint at all.
STRADDLE= {'E': ['A'], 'F': ['D']}
OUTER = ('A', 'D')
DS2 = [('A','B'), ('C','D')]
for k in CLEFT:
    assert CLEFT[k] in STRADDLE[k], 'the gripped DBD must carry this KorA\'s V47 pair'
assert sorted(sum(STRADDLE.values(), [])) == sorted(OUTER), 'V47 only on the outer protomers'
assert all(o in (p[0], p[1]) for o in OUTER for p in DS2 if o in p), 'outer protomers must be rod ends'
assert OUTER == ('A', 'D'), 'rod A-B-C-D has its outer protomers at A and D'

C = []
def add(c1, r1, c2, r2, note, d=6.0):
    C.append((c1, r1, c2, r2, d, note))

add('A',43,'B',46,'rod DS2 (A-B)')
add('B',17,'C', 6,'rod DS1 (B-C)')
add('C',43,'D',46,'rod DS2 (C-D)')
for a, b in CLEFT.items():
    add(a,46,b,59,'cleft Y46-Q59 (%s-%s)' % (a, b))
add('E',69,'F',81,'KorA homodimer H69-N81')
for a, b in CLEFT.items():
    add(b,60,a,33,'NEW KorA-DBD W60-F33 (%s-%s)' % (b, a))
    add(b,54,a,37,'NEW KorA-DBD R54-D37 (%s-%s)' % (b, a))
for a, bs in STRADDLE.items():
    for b in bs:
        add(a, 9, b, 47, 'NEW straddle I9-V47 (%s-%s)' % (a, b))

pins = [('M',1,'N',L), ('M',L,'N',1)]

lines = ['# 4 KorB + 2 KorA (one KorA dimer) + %d bp, hexamer-v2 restraint scheme.' % L,
         'version: 1', 'sequences:']
for c in 'ABCD': lines += ['  - protein:', '      id: %s' % c, '      sequence: %s' % KORB]
for c in 'EF':   lines += ['  - protein:', '      id: %s' % c, '      sequence: %s' % KORA]
for c, s in (('M', top), ('N', bot)):
    lines += ['  - dna:', '      id: %s' % c, '      sequence: %s' % s]
lines += ['constraints:']
for c1, r1, c2, r2, d, note in C:
    lines += ['  - contact:', '      token1: [%s, %d]' % (c1, r1),
              '      token2: [%s, %d]' % (c2, r2),
              '      max_distance: %.1f' % d, '      force: true']
for c1, r1, c2, r2 in pins:
    lines += ['  - contact:', '      token1: [%s, %d]' % (c1, r1),
              '      token2: [%s, %d]' % (c2, r2),
              '      max_distance: 4.0', '      force: true']

txt = '\n'.join(lines) + '\n'
Y = yaml.safe_load(txt)
assert len(Y['sequences']) == 8
assert len(Y['constraints']) == len(C) + 2 == 14
open('boltz_korab_tet42_60bp.yaml', 'w').write(txt)

print('%-3s %-12s %-12s %6s  %s' % ('#', 'token1', 'token2', 'maxD', 'what'))
for i, (c1, r1, c2, r2, d, note) in enumerate(C, 1):
    print('%-3d %-12s %-12s %6.1f  %s' % (i, '%s %s%d' % (c1, res(c1,r1), r1),
          '%s %s%d' % (c2, res(c2,r2), r2), d, note))
for i, (c1, r1, c2, r2) in enumerate(pins, len(C)+1):
    print('%-3d %-12s %-12s %6.1f  terminal base-pair pin (%s:%s)' % (
          i, '%s %d' % (c1, r1), '%s %d' % (c2, r2), 4.0,
          top[r1-1] if c1=='M' else bot[r1-1], bot[r2-1] if c2=='N' else top[r2-1]))
print('\ntotal %d restraints, all force: true' % len(Y['constraints']))
