"""Two hexamer variants on the SAME 80 bp duplex as v2, to break the confound.

v2 changed three things at once (duplex 100 -> 80 bp, +8 KorA-DBD restraints,
+4 KorA I9 - KorB V47 restraints, +2 terminal pins), so the tighter curvature
and closer hook spacing could not be attributed to V47.  Both variants below
hold the duplex, the rod restraints, the cleft restraints, the KorA homodimer
restraints, the 8 KorA-DBD restraints and the 2 terminal pins fixed, and change
ONLY what replaces the V47 pairs.

  noV47      v2 minus the four I9-V47 pairs.           25 -> 21 restraints
             The clean control: anything that differs from v2 is V47.

  adjgroove  v2 minus the four I9-V47 pairs, plus six
             KorB Arg68 -> DNA restraints that place
             consecutive protomers one helical turn
             apart along the duplex.                   25 -> 27 restraints
             Tests the opposite hypothesis to straddling: that adjacent DBDs
             occupy ADJACENT minor grooves rather than grooves separated by a
             major groove.

Why Arg68 and why DNA pins.  A Boltz contact restraint is an UPPER bound on a
residue-residue distance, so it can pull two things together but cannot hold
them apart; a protein-protein restraint between neighbouring DBDs would drive
them into the SAME groove, which is the opposite of what is wanted.  Spacing
can therefore only be imposed by pinning each hook to a different, spaced base
pair.  Arg68 is used because it is the arginine that actually inserts (90.6%
of MD frames, against 43.6% for Arg66) and because the 9-11 bp cis MD footprint
spacing this design targets was measured on Arg68.
"""
import yaml, json, sys

SRC = 'boltz_korab_hex_alt100_v2.yaml'
Y = yaml.safe_load(open(SRC))
prot, dna = {}, {}
for e in Y['sequences']:
    for k, v in e.items():
        ids = v['id'] if isinstance(v['id'], list) else [v['id']]
        for i in ids:
            (dna if k == 'dna' else prot)[i] = v['sequence']

KORB = [c for c, s in prot.items() if s.startswith('MNLDEL')]
KORA = [c for c, s in prot.items() if s.startswith('MIEQ')]
assert sorted(KORB) == list('ABCDEF') and sorted(KORA) == list('GHIJ')
top, bot = dna['M'], dna['N']
L = len(top)
assert L == 80 and len(Y['constraints']) == 25

def res(ch, i):
    return (prot.get(ch) or dna[ch])[i - 1]

# ---- identify the four KorA I9 - KorB V47 pairs ------------------------
V47 = []
for c in Y['constraints']:
    t = c['contact']; a, b = t['token1'], t['token2']
    if a[0] in KORA and a[1] == 9 and b[0] in KORB and b[1] == 47:
        assert res(a[0], 9) == 'I' and res(b[0], 47) == 'V'
        V47.append(c)
assert len(V47) == 4, 'expected exactly four I9-V47 pairs, found %d' % len(V47)
BASE = [c for c in Y['constraints'] if c not in V47]
assert len(BASE) == 21

# ---- the rod order, read off the DS2/DS1 rod restraints ----------------
# v2's rod restraints are A43-B46, B17-C6, C43-D46, D17-E6, E43-F46, so the
# rod runs A-B-C-D-E-F; this is asserted rather than assumed.
rod_pairs = []
for c in BASE:
    t = c['contact']; a, b = t['token1'], t['token2']
    if a[0] in KORB and b[0] in KORB:
        rod_pairs.append((a[0], b[0]))
assert rod_pairs == [('A','B'),('B','C'),('C','D'),('D','E'),('E','F')], rod_pairs
ROD = list('ABCDEF')

# ---- adjacent-groove pins ---------------------------------------------
# Successive minor grooves on the same face of B-DNA are one helical turn
# apart, 10.5 bp.  Six protomers at 10 bp spacing span 50 bp, centred on the
# 80 bp duplex: 16, 26, 36, 46, 56, 66.  Pinned to strand M.
PIN_START, PIN_STEP = 16, 10
pins = [(ROD[i], 68, 'M', PIN_START + i * PIN_STEP) for i in range(len(ROD))]
assert all(1 <= p[3] <= L for p in pins)
assert pins[-1][3] - pins[0][3] == 50
for ch, r, dch, p in pins:
    assert res(ch, r) == 'R', 'KorB %d is not an arginine' % r

def emit(name, extra, note):
    lines = ['# %s' % note, 'version: 1', 'sequences:']
    for c in sorted(KORB): lines += ['  - protein:', '      id: %s' % c, '      sequence: %s' % prot[c]]
    for c in sorted(KORA): lines += ['  - protein:', '      id: %s' % c, '      sequence: %s' % prot[c]]
    for c in ('M', 'N'):   lines += ['  - dna:', '      id: %s' % c, '      sequence: %s' % dna[c]]
    lines += ['constraints:']
    for c in BASE + extra:
        t = c['contact']
        lines += ['  - contact:',
                  '      token1: [%s, %d]' % tuple(t['token1']),
                  '      token2: [%s, %d]' % tuple(t['token2']),
                  '      max_distance: %.1f' % t['max_distance'],
                  '      force: true']
    txt = '\n'.join(lines) + '\n'
    out = yaml.safe_load(txt)
    assert len(out['sequences']) == 12
    assert len(out['constraints']) == len(BASE) + len(extra)
    fn = 'boltz_korab_hex_%s.yaml' % name
    open(fn, 'w').write(txt)
    print('\n== %s -> %s  (%d restraints)' % (name, fn, len(out['constraints'])))
    for i, c in enumerate(out['constraints'], 1):
        t = c['contact']; a, b = t['token1'], t['token2']
        la = '%s %s%d' % (a[0], res(a[0], a[1]), a[1]) if a[0] not in 'MN' else '%s %d(%s)' % (a[0], a[1], res(a[0], a[1]))
        lb = '%s %s%d' % (b[0], res(b[0], b[1]), b[1]) if b[0] not in 'MN' else '%s %d(%s)' % (b[0], b[1], res(b[0], b[1]))
        print('  %2d  %-12s %-12s  %.1f' % (i, la, lb, t['max_distance']))
    return fn

emit('80bp_noV47', [],
     '6 KorB + 4 KorA + 80 bp. v2 restraints MINUS the four KorA I9 - KorB V47 pairs.')

extra = [{'contact': {'token1': [ch, r], 'token2': [dch, p],
                      'max_distance': 6.0, 'force': True}} for ch, r, dch, p in pins]
emit('80bp_adjgroove', extra,
     '6 KorB + 4 KorA + 80 bp. v2 minus the V47 pairs, plus six Arg68-to-DNA pins '
     'at 10 bp spacing so consecutive protomers occupy adjacent minor grooves.')
