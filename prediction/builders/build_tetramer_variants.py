"""Build the three half-restrained tetramer variants on real trw island DNA.

Chains: A-D = KorB, E-H = KorA, I/J = DNA. KorA dimers are E-F and G-H.
Cleft (wedge) restraints in the original run: E->A, F->B, G->C, H->D.

v1  no restraints involving KorA at all (KorB DS1/DS2 only)
v2  KorA dimer restraints kept; wedge restraints on ONE protomer per KorA dimer
    (E->A and G->C); partners F and H left free
v3  as v2 plus the far-face restraints on the OTHER protomer of each dimer
    (F->B and H->D), using the post-RGR face KorB 77/78/80 against KorA 28/24/85
"""
import re
import numpy as np

PAT = r'- contact:\s*\n\s*token1: \[(\w), (\d+)\]\s*\n\s*token2: \[(\w), (\d+)\]\s*\n\s*max_distance: ([\d.]+)\s*\n\s*force: (\w+)'
src = open('boltz_korab_tetramer.yaml').read()
cons = re.findall(PAT, src)
assert len(cons) == 29, len(cons)

KORB, KORA = set('ABCD'), set('EFGH')
def cls(a, r1, b, r2):
    if a in KORB and b in KORB:
        return 'DS1' if max(r1, r2) <= 24 else 'DS2'
    if a in KORA and b in KORA:
        return 'KorAdim'
    return 'cleft'

parsed = [(a, int(r1), b, int(r2), float(md), cls(a, int(r1), b, int(r2))) for a, r1, b, r2, md, _ in cons]
for t in ['DS1', 'DS2', 'cleft', 'KorAdim']:
    print(t, sum(1 for p in parsed if p[5] == t))
print()
for p in parsed:
    if p[5] in ('cleft', 'KorAdim'):
        print('  %-8s %s%-3d %s%-3d %.1f' % (p[5], p[0], p[1], p[2], p[3], p[4]))

# real trw island operator with 30 bp of genuine genomic flank each side = 80 bp
seq = ''.join(l.strip() for l in open('bhe_genome.fa') if not l.startswith('>')).upper()
start = 1812147            # 1-based start of the 20mer ATCAAAATTGAAATAATGAT
flank = 30
top = seq[start - 1 - flank: start - 1 + 20 + flank]
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
bot = ''.join(comp[c] for c in reversed(top))
assert len(top) == 80 and seq[start - 1:start + 19] == 'ATCAAAATTGAAATAATGAT'
print('\n80 bp construct, AT %.0f%%' % (100 * sum(c in 'AT' for c in top) / 80))
print('  top', top)
print('  bot', bot)

FARFACE = [(77, 28), (78, 24), (80, 85)]     # KorB resid, KorA resid
WEDGE_KEEP = {'E': 'A', 'G': 'C'}            # protomer -> its KorB partner
FAR_APPLY = {'F': 'B', 'H': 'D'}

header = src.split('version: 1')[0]
body = src[src.index('version: 1'):src.index('constraints:')]
body = re.sub(r'(sequence: )([ACGT]{20,})', lambda m: m.group(1) + (top if 'ATTAAAATT' in m.group(2) else bot), body)
assert top in body and bot in body

def emit(keep):
    out = ['constraints:']
    for a, r1, b, r2, md, c in keep:
        out.append('  - contact:')
        out.append('      token1: [%s, %d]' % (a, r1))
        out.append('      token2: [%s, %d]' % (b, r2))
        out.append('      max_distance: %.1f' % md)
        out.append('      force: true')
    return '\n'.join(out) + '\n'

variants = {}
# v1: KorB-KorB only
variants['v1_noKorA'] = [p for p in parsed if p[5] in ('DS1', 'DS2')]
# v2: drop cleft restraints on F and H
keep2 = [p for p in parsed if p[5] in ('DS1', 'DS2', 'KorAdim')]
keep2 += [p for p in parsed if p[5] == 'cleft' and (p[0] in WEDGE_KEEP or p[2] in WEDGE_KEEP)
          and not (p[0] in FAR_APPLY or p[2] in FAR_APPLY)]
variants['v2_oneside'] = keep2
# v3: v2 plus far-face on F and H
keep3 = list(keep2)
for ka, kb in FAR_APPLY.items():
    for rb, ra in FARFACE:
        keep3.append((ka, ra, kb, rb, 5.0, 'farface'))
variants['v3_bothsides'] = keep3

notes = {
 'v1_noKorA': 'no restraints involving KorA: KorB DS1/DS2 only, KorA free to dock anywhere',
 'v2_oneside': 'KorA dimer restraints kept; wedge restraints on one protomer per KorA dimer (E,G), partners F and H free',
 'v3_bothsides': 'as v2 plus far-face restraints (KorB 77/78/80 vs KorA 28/24/85) on the free protomers F and H',
}
for name, keep in variants.items():
    hdr = ('# KorB4 + KorA4 on 80 bp of real B. henselae trw island DNA\n'
           '# BX897699.1:%d-%d, centred on the duplicated operator ATCAAAATTGAAATAATGAT\n'
           '# variant %s: %s\n' % (start - flank, start + 19 + flank, name, notes[name]))
    open('boltz_korab_tetramer_%s.yaml' % name, 'w').write(hdr + body + emit(keep))
    n = {}
    for p in keep:
        n[p[5]] = n.get(p[5], 0) + 1
    print('%-16s %2d restraints  %s' % (name, len(keep), n))
