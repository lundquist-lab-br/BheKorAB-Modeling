"""Alternating KorB hexamer, v2: reinforced KorA-DBD interface and straddling centre.

Starts from boltz_korab_hex_alt100.yaml (11 restraints) and ADDS 12, all at the
same max_distance 6.0 with force: true. Nothing is removed.

1. KorA-DBD interface, two new pairs per KorA-KorB couple, on top of the
   existing Y46-Q59 cleft contact. Applied to the four couples that already
   carry a cleft restraint, A-G, D-H, C-I and F-J:
       KorB W60 - KorA F33
       KorB R54 - KorA D37
   These come from the unrestrained reference ensembles, where KorB 60 is the
   single most contacted residue and 54 the third.

2. Straddling centre. Each CENTRAL DBD is tied to the KorA bound to its DS2
   partner, to encourage the major-groove straddle rather than two DBDs
   crowding one groove:
       KorA I9 - KorB V47
   The rod is A-B-C-D-E-F with DS2 at (A,B), (C,D), (E,F), so B's DS2 partner
   is A which carries G, C's is D which carries H, D's is C which carries I,
   and E's is F which carries J. That gives B-G, C-H, D-I and E-J, which is
   the mapping Karl specified from hexamer model 45.
"""
import json
import yaml

old = yaml.safe_load(open('boltz_korab_hex_alt100.yaml'))
prot = {s['protein']['id']: s['protein']['sequence'] for s in old['sequences'] if 'protein' in s}
dna  = {s['dna']['id']: s['dna']['sequence'] for s in old['sequences'] if 'dna' in s}
KORB, KORA = prot['A'], prot['G']

# ---- trim 10 bp from each end of the 100 bp duplex, per Karl 30 Nov.
# The 100 bp layout is [L10 BOX] x3 + R10, so cutting the outer flanks leaves
# BOX + 10 bp spacer + BOX + 10 bp spacer + BOX = 80 bp, three intact kor
# boxes and no flanking sequence. Karl chose this over keeping flanks.
BOX = 'ATCAAAATTGAAATAATGAT'
_full = dna['M']
assert len(_full) == 100 and _full.count(BOX) == 3
top = _full[10:90]
_comp = {'A':'T','T':'A','G':'C','C':'G'}
bot = ''.join(_comp[c] for c in reversed(top))
assert len(top) == 80 and top.count(BOX) == 3
assert top.startswith(BOX) and top.endswith(BOX)

KORB_IDS = ['A','B','C','D','E','F']
KORA_IDS = ['G','H','I','J']
assert all(prot[c] == KORB for c in KORB_IDS) and all(prot[c] == KORA for c in KORA_IDS)
for num, exp, seq in [(60,'W',KORB),(54,'R',KORB),(47,'V',KORB),(59,'Q',KORB),
                      (33,'F',KORA),(37,'D',KORA),(9,'I',KORA),(46,'Y',KORA)]:
    assert seq[num-1] == exp, (num, exp, seq[num-1])

MD = old['constraints'][0]['contact']['max_distance']
assert MD == 6.0
R = [(c['contact']['token1'][0], c['contact']['token1'][1],
      c['contact']['token2'][0], c['contact']['token2'][1]) for c in old['constraints']]
assert len(R) == 11

# ---- couples that already carry the Y46-Q59 cleft restraint
CLEFT = {a: b for a, ra, b, rb in R if ra == 46 and rb == 59}       # KorA -> KorB
assert CLEFT == {'G':'A','H':'D','I':'C','J':'F'}, CLEFT

NEW = []
for ka, kb in sorted(CLEFT.items()):
    NEW.append((kb, 60, ka, 33))        # KorB W60 - KorA F33
    NEW.append((kb, 54, ka, 37))        # KorB R54 - KorA D37

# ---- straddle pairs: central DBD -> KorA bound to its DS2 partner
DS2 = [('A','B'), ('C','D'), ('E','F')]
partner = {}
for x, y in DS2:
    partner[x] = y; partner[y] = x
kora_of = {v: k for k, v in CLEFT.items()}                           # KorB -> KorA
CENTRAL = ['B','C','D','E']
straddle = {}
for kb in CENTRAL:
    ds2p = partner[kb]
    straddle[kb] = kora_of[ds2p]
assert straddle == {'B':'G','C':'H','D':'I','E':'J'}, straddle
for kb, ka in sorted(straddle.items()):
    NEW.append((ka, 9, kb, 47))         # KorA I9 - KorB V47

assert len(NEW) == 12

# ---- 3. pin the two terminal base pairs, to stop the duplex unravelling.
# Pairing is M residue i with N residue L+1-i, so the ends are M1-N100 and
# M100-N1. These use a TIGHTER max_distance than the protein restraints: a
# Watson-Crick pair has its closest heavy atoms about 2.8 A apart, so 4.0 A
# (the lowest Boltz accepts) is satisfied by an intact pair and violated by a
# broken one, whereas 6.0 would tolerate a partly opened end.
L_DNA = len(top)
assert len(bot) == L_DNA
TERM_MD = 4.0
TERM = [('M', 1, 'N', L_DNA), ('M', L_DNA, 'N', 1)]

assert not set(NEW) & set(R)
ALL = R + NEW
assert len(ALL) == 23 and len(set(ALL)) == 23

L = ['# KorB6 + KorA4 hexamer on 100 bp, v2: reinforced KorA-DBD interface',
     '# rod A-B-C-D-E-F, DS2-DS1-DS2-DS1-DS2; KorA dimers G-H and I-J',
     '# 23 restraints at max_distance 6.0, force true (11 carried over + 12 new)',
     '#   new KorA-DBD:  KorB W60-KorA F33 and KorB R54-KorA D37 on A-G, D-H, C-I, F-J',
     '#   new straddle:  KorA I9-KorB V47 on B-G, C-H, D-I, E-J',
     '#   terminal base pairs pinned at max_distance 4.0',
     'version: 1', 'sequences:']
for cid in KORB_IDS:
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORB]
for cid in KORA_IDS:
    L += ['  - protein:', '      id: %s' % cid, '      sequence: %s' % KORA]
L += ['  - dna:', '      id: M', '      sequence: %s' % top,
      '  - dna:', '      id: N', '      sequence: %s' % bot, 'constraints:']
for a, ra, b, rb in ALL:
    L += ['  - contact:', '      token1: [%s, %d]' % (a, ra),
          '      token2: [%s, %d]' % (b, rb), '      max_distance: %.1f' % MD, '      force: true']
for a, ra, b, rb in TERM:
    L += ['  - contact:', '      token1: [%s, %d]' % (a, ra),
          '      token2: [%s, %d]' % (b, rb), '      max_distance: %.1f' % TERM_MD, '      force: true']
open('boltz_korab_hex_alt100_v2.yaml','w').write('\n'.join(L) + '\n')
y = yaml.safe_load(open('boltz_korab_hex_alt100_v2.yaml'))
assert len(y['sequences']) == 12 and len(y['constraints']) == 25
mds = [c['contact']['max_distance'] for c in y['constraints']]
assert mds.count(6.0) == 23 and mds.count(4.0) == 2

chai = dict(inputFormat='sequence', proteins=[KORB]*6 + [KORA]*4, dnas=[top, bot],
            contactRestraints=[dict(chainA=a, chainB=b, res_idxA=ra, res_idxB=rb) for a,ra,b,rb in ALL+TERM],
            restraintsMinDistance=0, restraintsMaxDistance=MD,
            useMSA=True, numRecycles=5, numSamples=5, runIpsae=True)
json.dump(chai, open('chai_korab_hex_alt100_v2.json','w'), indent=1)

name = lambda c, n: '%s%s%d' % (c, (KORB if c in KORB_IDS else KORA)[n-1], n)
print('%-4s %-16s %s' % ('#','restraint','role'))
for i,(a,ra,b,rb) in enumerate(ALL,1):
    if i <= 11:  role = 'carried over'
    elif (ra,rb) in ((60,33),(54,37)): role = 'NEW KorA-DBD interface'
    else: role = 'NEW straddle (central DBD to DS2 partner KorA)'
    print('%-4d %-16s %s' % (i, '%s-%s' % (name(a,ra), name(b,rb)), role))
print('\nKorA-DBD couples : %s' % ', '.join('%s-%s' % (v,k) for k,v in sorted(CLEFT.items())))
print('straddle couples : %s' % ', '.join('%s-%s' % (k,v) for k,v in sorted(straddle.items())))
print('constraints: 11 -> %d' % len(ALL))
