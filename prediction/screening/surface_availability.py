"""Is any DS1 or DS2 surface still free in the closed ring, so that rings could
polymerise, or is every oligomerisation surface consumed?

For each KorB protomer, each canonical interface residue is scored as
    burial = 1 - SASA(residue in the assembly) / SASA(residue in the isolated chain)
A surface is 'consumed' when its core residues are buried, 'available' when they
are as exposed as in the free protomer.

Run on closed rings and, as a control, on an open DS1-DS2-DS1 rod, where the two
terminal protomers MUST have a free DS2 surface. If the control behaves as
expected the method is reading the right thing.
"""
import glob, os, sys
import numpy as np
import pandas as pd
import freesasa

freesasa.setVerbosity(freesasa.silent)
DS1_CORE = [3, 6, 9, 13, 17]          # Leu3 Leu6 Met9 Ile13 Leu17
DS1_ALL = [3, 6, 9, 10, 13, 17, 20]
DS2_CORE = [32, 35, 39, 43, 46]       # Ile32 Ile35 His39 Ile43 Leu46
DS2_ALL = [25, 28, 29, 32, 35, 39, 41, 43, 46, 47]
NUC = {'DA', 'DG', 'DT', 'DC'}

def chain_lines(path):
    out = {}
    for l in open(path):
        if l.startswith('ATOM  '):
            out.setdefault(l[21], []).append(l)
    return out

def sasa_by_residue(lines, tmp):
    with open(tmp, 'w') as fh:
        fh.writelines(lines)
        fh.write('END\n')
    st = freesasa.Structure(tmp)
    res = freesasa.calc(st)
    out = {}
    for i in range(st.nAtoms()):
        key = (st.chainLabel(i), int(st.residueNumber(i)))
        out[key] = out.get(key, 0.0) + res.atomArea(i)
    return out

def analyse(path, label):
    cl = chain_lines(path)
    korb = [c for c, L in cl.items()
            if L and L[0][17:20].strip() not in NUC and max(int(x[22:26]) for x in L) == 89]
    allsasa = sasa_by_residue([l for L in cl.values() for l in L], '/tmp/_asm.pdb')
    rows = []
    for c in korb:
        free = sasa_by_residue(cl[c], '/tmp/_free.pdb')
        def burial(resids):
            num = sum(free.get((c, r), 0) - allsasa.get((c, r), 0) for r in resids)
            den = sum(free.get((c, r), 0) for r in resids)
            return num / den if den > 0 else np.nan
        rows.append(dict(model=label, chain=c,
                         DS1_core=round(burial(DS1_CORE), 2), DS1_all=round(burial(DS1_ALL), 2),
                         DS2_core=round(burial(DS2_CORE), 2), DS2_all=round(burial(DS2_ALL), 2)))
    return pd.DataFrame(rows)

TARGETS = [
    ('ring b2/39', 'ens/korab_tet_relaxed60_b2/**/result_model_39.pdb'),
    ('ring b1/59', 'ens/korab_tet_relaxed60_b1/**/result_model_59.pdb'),
    ('ring b2/91', 'ens/korab_tet_relaxed60_b2/**/result_model_91.pdb'),
    ('rod v0/56 (control)', 'ens/korab_tet_v0_allwedge_100/**/result_model_56.pdb'),
    ('rod v1/95 (control)', 'ens/korab_tet_v1_noKorA_100/**/result_model_95.pdb'),
]
frames = []
for label, pat in TARGETS:
    hits = glob.glob(pat, recursive=True)
    if not hits:
        print('missing', pat); continue
    frames.append(analyse(hits[0], label))
df = pd.concat(frames)
df.to_csv('surface_availability.csv', index=False)
print('burial of each oligomerisation surface (1.00 = fully consumed, 0.00 = as exposed as a free protomer)')
print(df.to_string(index=False))
print('\nper model, how many protomers still have a FREE surface (core burial < 0.30)?')
g = df.assign(free_DS1=(df.DS1_core < 0.30).astype(int),
              free_DS2=(df.DS2_core < 0.30).astype(int)).groupby('model')[['free_DS1', 'free_DS2']].sum()
print(g.to_string())
