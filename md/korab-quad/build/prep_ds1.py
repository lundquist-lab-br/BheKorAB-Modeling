"""Split the two DS1 starting structures into CHARMM-ready segment files.

  ds1_nodna.pdb         -> korab_ds1_nodna_build/   PROA..PROD
  composite_ds1_dna.pdb -> korab_ds1_dna_build/     PROA..PROD, DNAA, DNAB

Same conversions as prep_composite.py: hydrogens stripped, ILE CD1 -> CD,
HIS -> HSD/HSE (KorB 39/52 HSD, KorA 69 HSE), terminal O/OXT -> OT1/OT2,
DNA DA/DT/DG/DC -> ADE/THY/GUA/CYT, OP1/OP2 -> O1P/O2P, C7 -> C5M, and the
5'-terminal phosphate dropped so the 5TER patch applies.
"""
import os

SEG = {'A': ('PROA', 'KorB'), 'B': ('PROB', 'KorB'),
       'C': ('PROC', 'KorA'), 'D': ('PROD', 'KorA'),
       'E': ('DNAA', 'DNA'), 'F': ('DNAB', 'DNA')}
HIS = {'KorB': {39: 'HSD', 52: 'HSD'}, 'KorA': {69: 'HSE'}}
NA = {'DA': 'ADE', 'DT': 'THY', 'DG': 'GUA', 'DC': 'CYT'}
NA_ATOM = {'OP1': 'O1P', 'OP2': 'O2P', 'C7': 'C5M'}

for SRC, OUT in (('ds1_nodna.pdb', 'korab_ds1_nodna_build'),
                 ('composite_ds1_dna.pdb', 'korab_ds1_dna_build')):
    os.makedirs(OUT, exist_ok=True)
    lines = {}
    for l in open(SRC):
        if not l.startswith('ATOM'): continue
        el, an = l[76:78].strip(), l[12:16].strip()
        if el == 'H' or (not el and an.startswith('H')): continue
        lines.setdefault(l[21], []).append(l)

    print('\n=== %s -> %s/' % (SRC, OUT))
    print('%-6s %-5s %5s %6s %6s %7s' % ('seg', 'kind', 'nres', 'first', 'last', 'natoms'))
    for cid, (seg, kind) in SEG.items():
        recs = lines.get(cid, [])
        if not recs: continue
        resids = sorted({int(r[22:26]) for r in recs})
        last = max(resids)
        out = []
        for l in recs:
            rn, an, ri = l[17:20].strip(), l[12:16].strip(), int(l[22:26])
            if kind == 'DNA':
                if ri == 1 and an in ('P', 'OP1', 'OP2', 'O1P', 'O2P'): continue
                an = NA_ATOM.get(an, an); rn = NA.get(rn, rn)
            else:
                if rn == 'ILE' and an == 'CD1': an = 'CD'
                if rn == 'HIS': rn = HIS[kind].get(ri, 'HSD')
                if ri == last and an == 'OXT': an = 'OT2'
                if ri == last and an == 'O': an = 'OT1'
            nm = (' %-3s' % an) if len(an) < 4 else an
            out.append('%s%s%s%-4s%s' % (l[:12], nm, l[16], rn, l[21:]))
        with open(os.path.join(OUT, seg + '.pdb'), 'w') as fh:
            for i, o in enumerate(out, 1):
                fh.write('%s%5d%s' % (o[:6], i, o[11:]))
            fh.write('END\n')
        print('%-6s %-5s %5d %6d %6d %7d' % (seg, kind, len(resids), min(resids), max(resids), len(out)))
    for cid, (seg, kind) in SEG.items():
        if kind == 'DNA' or cid not in lines: continue
        his = sorted({int(l[22:26]) for l in lines[cid] if l[17:20].strip() == 'HIS'})
        cys = sorted({int(l[22:26]) for l in lines[cid] if l[17:20].strip() == 'CYS'})
        print('  %s (%s): HIS %s -> %s | CYS %s' % (seg, kind, his,
              [HIS[kind].get(h, 'HSD') for h in his], cys if cys else 'none'))
