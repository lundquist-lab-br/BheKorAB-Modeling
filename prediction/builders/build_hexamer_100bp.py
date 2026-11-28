"""Hexamer on 100 bp: three native trw operators, 10 bp of genuine genomic flank
upstream of each and 10 bp downstream of the last.

layout  [L10 BOX] [L10 BOX] [L10 BOX] R10   = 3*(10+20) + 10 = 100 bp
so every box keeps its real upstream flank, consecutive boxes are separated by
10 bp, and both ends of the duplex carry flanking sequence.
L10/BOX/R10 are the three parts of BX897699.1:1812137-1812176.
Restraints unchanged (the original 46).
"""
import re

seq = ''.join(l.strip() for l in open('bhe_genome.fa') if not l.startswith('>')).upper()
start, flank = 1812147, 10
L10 = seq[start - 1 - flank: start - 1]
BOX = seq[start - 1: start + 19]
R10 = seq[start + 19: start + 19 + flank]
assert BOX == 'ATCAAAATTGAAATAATGAT' and len(L10) == 10 and len(R10) == 10
top = (L10 + BOX) * 3 + R10
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
bot = ''.join(comp[c] for c in reversed(top))
assert len(top) == 100 and top.count(BOX) == 3

src = open('boltz_korab_hexamer.yaml').read()
dna = re.findall(r'sequence: ([ACGT]{30,})', src)
assert len(dna) == 2
out = src.replace(dna[0], top).replace(dna[1], bot)
hdr = ('# KorB6 + KorA6 on 100 bp: three native trw island operators with genomic flanks\n'
       '# layout [L10 BOX]x3 + R10, parts taken from BX897699.1:%d-%d\n'
       '# L10=%s  BOX=%s  R10=%s\n' % (start - flank, start + 19 + flank, L10, BOX, R10))
out = hdr + out[out.index('version: 1'):]
open('boltz_korab_hexamer_100bp.yaml', 'w').write(out)
print('old %d bp -> new %d bp, boxes %d, restraints %d, AT %.0f%%'
      % (len(dna[0]), len(top), top.count(BOX), len(re.findall(r'token1', out)),
         100 * sum(c in 'AT' for c in top) / len(top)))
print('top:', top)
