"""Kink analysis of KorB helix 1 (the DS1 segment, residues 2-24).

Kink angle at position k = angle between the helix axis fitted to CA 2..k and
the axis fitted to CA k..24, each fit using at least 7 residues, so k runs
9..17.  The reported kink is the maximum over k and the k at which it occurs.
Straightness is the RMS distance of CA 2..24 from a single best-fit line; an
unkinked alpha-helix sits near 0.6-0.9 A because of the helical radius.
i->i+4 CA distance is reported at the kink site (ideal alpha-helix 6.2 A).

Run over the two MD donors and the whole 500-model no-DNA ensemble.
"""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import glob, os, re
import numpy as np, pandas as pd

ROOT = KORAB_DATA + "/KorA/Boltz2"
LO, HI = 2, 24

def ca_chains(path):
    out = {}
    for l in open(path):
        if l.startswith('ATOM  ') and l[12:16].strip() == 'CA':
            out.setdefault(l[21], {})[int(l[22:26])] = (
                np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]),
                float(l[60:66]) if l[60:66].strip() else np.nan)
    return out

def axis(P):
    C = P - P.mean(0)
    v = np.linalg.svd(C)[2][0]
    return v

def line_rms(P):
    C = P - P.mean(0)
    v = axis(P)
    perp = C - np.outer(C @ v, v)
    return float(np.sqrt((perp ** 2).sum(1).mean()))

def analyse(ca, nres):
    if max(ca) != nres: return None
    try:
        P = np.array([ca[i][0] for i in range(LO, HI + 1)])
    except KeyError:
        return None
    best = (0.0, None)
    for k in range(LO + 7, HI - 6):
        a = axis(np.array([ca[i][0] for i in range(LO, k + 1)]))
        b = axis(np.array([ca[i][0] for i in range(k, HI + 1)]))
        if np.dot(a, b) < 0: b = -b
        ang = float(np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1))))
        if ang > best[0]: best = (ang, k)
    k = best[1]
    d14 = float(np.linalg.norm(ca[k + 4][0] - ca[k][0])) if (k and k + 4 in ca) else np.nan
    plddt = float(np.nanmean([ca[i][1] for i in range(LO, HI + 1)]))
    return dict(kink_deg=round(best[0], 1), kink_at=k, line_rms=round(line_rms(P), 2),
                ca_i_i4_at_kink=round(d14, 2), plddt_helix1=round(plddt, 1))

rows = []
for path, label in (('composite_arriving.pdb', 'MD donor DS2 model200'),
                    ('ds1_nodna.pdb', 'MD donor DS1 model85')):
    for ch, ca in ca_chains(path).items():
        r = analyse(ca, 89)
        if r: rows.append(dict(source=label, model=np.nan, chain=ch, **r))

files = glob.glob(os.path.join(ROOT, 'KorAx2_KorBx2_no_DNA-pdb-files', '**', 'result_model_*.pdb'),
                  recursive=True)
for f in files:
    m = re.search(r'result_model_(\d+)[_.]', os.path.basename(f))
    if not m: continue
    for ch, ca in ca_chains(f).items():
        r = analyse(ca, 89)
        if r: rows.append(dict(source='no-DNA ensemble', model=int(m.group(1)), chain=ch, **r))

d = pd.DataFrame(rows)
d.to_csv('kink_helix1.csv', index=False)
don = d[d.source.str.startswith('MD donor')]
ens = d[d.source == 'no-DNA ensemble']
print('KorB helix 1 (res 2-24) kink, max inter-axis angle\n')
print(don[['source', 'chain', 'kink_deg', 'kink_at', 'line_rms', 'ca_i_i4_at_kink', 'plddt_helix1']].to_string(index=False))
print('\nno-DNA ensemble: %d KorB chains from %d models' % (len(ens), ens.model.nunique()))
print(ens[['kink_deg', 'line_rms', 'ca_i_i4_at_kink', 'plddt_helix1']].describe(
    percentiles=[.05, .25, .5, .75, .95]).round(2).to_string())
print('\nkink site distribution (residue at which the bend is largest):')
print(ens.kink_at.value_counts().sort_index().to_string())
print('\nfraction of ensemble chains with kink >= each donor value:')
for _, r in don.iterrows():
    print('  %s chain %s (%.1f deg): %.1f%% of ensemble chains bend at least this much'
          % (r.source, r.chain, r.kink_deg, 100.0 * (ens.kink_deg >= r.kink_deg).mean()))
