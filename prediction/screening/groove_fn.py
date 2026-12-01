"""KorA major-groove readout as an importable function.

This is `kora_groove_screen.py` with its ensemble-directory table and driver
removed, so `groove(path)` can be called from another screen without triggering
a full ensemble pass. The definitions, the reading-face residue list and the
major/minor atom sets are the same file; keep them in step if either changes.

Imported by `screen_s20.py` and the probe screens.
"""
"""KorA major-groove readout, per model, across every tetramer ensemble.

KorA reads the kor box through its major-groove face: Gln4, Arg27, Thr50, Gln51,
Arg52, Arg56, Trp58, Ala59, Asp60, Tyr63, with Arg52 and Tyr63 dominant. Counted
here as heavy-atom contacts below 4.0 A between those residues and major-groove
base edge atoms (purine N7/O6/N6, pyrimidine O4/N4/C7), with minor-groove
contacts (N3/O2) and backbone contacts (P/OP1/OP2) tallied separately for
contrast.

A KorA dimer counts as reading the groove when BOTH protomers make at least
three major-groove base contacts.
"""
import glob, os, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
MAJOR = {('DA', 'N7'), ('DA', 'N6'), ('DA', 'C5'), ('DG', 'N7'), ('DG', 'O6'),
         ('DT', 'O4'), ('DT', 'C7'), ('DT', 'C5M'), ('DC', 'N4'), ('DC', 'C5')}
MINOR = {('DA', 'N3'), ('DG', 'N3'), ('DG', 'N2'), ('DT', 'O2'), ('DC', 'O2')}
BACKBONE = {'P', 'OP1', 'OP2', 'O1P', 'O2P'}
NUC = ['DA', 'DG', 'DT', 'DC']

def groove(path):
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
    xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
    dna = [c for c in chains if isd[ch == c].all()]
    dmask = np.isin(ch, dna)
    majm = dmask & np.array([(r, a) in MAJOR for r, a in zip(rn, an)])
    minm = dmask & np.array([(r, a) in MINOR for r, a in zip(rn, an)])
    bbm = dmask & np.isin(an, list(BACKBONE))
    tmaj = cKDTree(xyz[majm]) if majm.any() else None
    tmin = cKDTree(xyz[minm]) if minm.any() else None
    tbb = cKDTree(xyz[bbm]) if bbm.any() else None
    per = []
    for c in kora:
        sel = (ch == c) & np.isin(ri, READFACE)
        p = xyz[sel]
        if not len(p):
            per.append((0, 0, 0)); continue
        nmaj = sum(len(x) for x in tmaj.query_ball_point(p, 4.0)) if tmaj else 0
        nmin = sum(len(x) for x in tmin.query_ball_point(p, 4.0)) if tmin else 0
        nbb = sum(len(x) for x in tbb.query_ball_point(p, 4.0)) if tbb else 0
        per.append((nmaj, nmin, nbb))
    # dimers are consecutive KorA chains
    dimers = []
    for i in range(0, len(kora) - 1, 2):
        a, b = per[i], per[i + 1]
        dimers.append(int(a[0] >= 3 and b[0] >= 3))
    return dict(kora_major=sum(p[0] for p in per),
                kora_minor=sum(p[1] for p in per),
                kora_backbone=sum(p[2] for p in per),
                kora_major_min=min(p[0] for p in per) if per else 0,
                dimers_reading=sum(dimers), n_dimers=len(dimers),
                per_chain_major=','.join(str(p[0]) for p in per))
