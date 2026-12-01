"""Split a Boltz-2 KorAB dimer + DNA model into psfgen-ready segment PDBs.

Chain map in the trw40 inputs: A,B = KorB (89 aa); C,D = KorA (97 aa);
E,F = the 40 bp duplex.  Output segments follow this project's convention
(korab_ds1_dna): PROA/PROB = KorB, PROC/PROD = KorA, DNAA/DNAB = DNA.

Conversions applied, to match the CHARMM36 topologies already in toppar/:
  DA/DC/DG/DT      -> ADE/CYT/GUA/THY
  OP1/OP2          -> O1P/O2P
  C7 (thymine Me)  -> C5M
  P/O1P/O2P of residue 1 of each strand are DROPPED, since psfgen applies
      `first 5TER`, which expects a 5'-OH terminus (matches DNAA.pdb of
      korab_ds1_dna, whose residue 1 begins at O5').
  HIS -> HSD at KorB 39 and 52, HSE at KorA 69 — the protonation convention
      established for this project.  These are the only histidines in
      either sequence, verified by indexing the sequences.
Hydrogens are not present in Boltz output and are built by psfgen.
"""
import os, sys, numpy as np

DNAMAP = {'DA': 'ADE', 'DC': 'CYT', 'DG': 'GUA', 'DT': 'THY'}
ATMAP  = {'OP1': 'O1P', 'OP2': 'O2P', 'C7': 'C5M'}
DROP_R1 = {'P', 'O1P', 'O2P'}

SEG = {'A': ('PROA', 'korb'), 'B': ('PROB', 'korb'),
       'C': ('PROC', 'kora'), 'D': ('PROD', 'kora'),
       'E': ('DNAA', 'dna'),  'F': ('DNAB', 'dna')}
HIS = {'korb': {39: 'HSD', 52: 'HSD'}, 'kora': {69: 'HSE'}}


def convert(src, outdir):
    os.makedirs(outdir, exist_ok=True)
    by = {k: [] for k in SEG}
    for l in open(src):
        if not l.startswith('ATOM'):
            continue
        if l[76:78].strip() == 'H':
            continue
        c = l[21]
        if c not in SEG:
            raise SystemExit('unexpected chain %r' % c)
        by[c].append(l)
    written = {}
    for c, (seg, kind) in SEG.items():
        out = []
        nres = 0
        lastres = max(int(l[22:26]) for l in by[c])
        for l in by[c]:
            rn = l[17:20].strip(); an = l[12:16].strip(); ri = int(l[22:26])
            if kind == 'dna':
                rn = DNAMAP[rn]
                an = ATMAP.get(an, an)
                if ri == 1 and an in DROP_R1:
                    continue
            else:
                if rn == 'HIS':
                    rn = HIS[kind][ri]          # KeyError if an unexpected His appears
                if an == 'OXT':
                    continue
                # CHARMM36 names isoleucine's delta carbon CD, not the PDB v3
                # CD1; without this psfgen leaves CD without coordinates.
                if rn == 'ILE' and an == 'CD1':
                    an = 'CD'
                # the CTER patch replaces the carbonyl O of the last residue
                # with OT1/OT2; supply OT1 and let psfgen guess OT2, which is
                # what the reference build (korab_ds1_dna/PROA.pdb) does.
                if ri == lastres and an == 'O':
                    an = 'OT1'
            nres = max(nres, ri)
            # strict PDB columns: 13-16 name, 17 altLoc, 18-20 resName,
            # 22 chainID, 23-26 resSeq, 31-54 coordinates, 73-76 segID.
            name = an.ljust(4) if len(an) == 4 else (' ' + an).ljust(4)
            out.append('ATOM  %5d %4s %3s %s%4d    %-24s  1.00  0.00      %-4s'
                       % (len(out) + 1, name, rn.rjust(3), c, ri,
                          l[30:54], seg))
        with open(os.path.join(outdir, seg + '.pdb'), 'w') as fh:
            fh.write('\n'.join(out) + '\nEND\n')
        written[seg] = (len(out), nres)
    return written


if __name__ == '__main__':
    src, outdir = sys.argv[1], sys.argv[2]
    w = convert(src, outdir)
    for s, (na, nr) in w.items():
        print('%-5s %5d atoms, %3d residues' % (s, na, nr))
    # solute extent, for sizing the cubic cell
    xyz = []
    for s in w:
        for l in open(os.path.join(outdir, s + '.pdb')):
            if l.startswith('ATOM'):
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    X = np.array(xyz)
    ext = X.max(0) - X.min(0)
    print('SOLUTE EXTENT %.1f x %.1f x %.1f A   (max %.1f)' % (*ext, ext.max()))
    print('cubic cell for 12 A clearance per side: %.1f A' % (ext.max() + 24.0))
