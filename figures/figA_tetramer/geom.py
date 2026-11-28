# -*- coding: utf-8 -*-
"""Camera, zoom regions, labels and DNA annotation for Figure Z."""
import json, itertools
import numpy as np, MDAnalysis as mda, warnings
warnings.filterwarnings('ignore')

u = mda.Universe('korb_cis_eq_end.pdb')
prot = u.select_atoms('protein'); dna = u.select_atoms('nucleic')
BASE = {'ADE': 'A', 'THY': 'T', 'GUA': 'G', 'CYT': 'C',
        'DA': 'A', 'DT': 'T', 'DG': 'G', 'DC': 'C'}

P = dna.select_atoms('name P').positions
e1 = np.linalg.svd(P - P.mean(0))[2][0]
if np.dot(u.select_atoms('segid PROA').center_of_geometry()
          - u.select_atoms('segid PROD').center_of_geometry(), e1) > 0:
    e1 = -e1
v = prot.center_of_geometry() - dna.center_of_geometry()
v -= e1 * np.dot(v, e1)
e2 = -v / np.linalg.norm(v)
R0 = np.vstack([e1, e2, np.cross(e1, e2)])
assert abs(np.linalg.det(R0) - 1) < 1e-6
solute = u.select_atoms('protein or nucleic'); C = solute.center_of_geometry()

def Rx(t):
    c, s = np.cos(t), np.sin(t); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def Ry(t):
    c, s = np.cos(t), np.sin(t); return np.array([[c,0,s],[0,1,0],[-s,0,c]])

heavy = u.select_atoms('protein and not name H*')
def occlusion(R, ag):
    """how much other protein sits in front of the labelled side chains"""
    s = (ag.positions - C) @ R.T
    o = (heavy.positions - C) @ R.T
    n = 0
    for p in s:
        d = np.hypot(o[:, 0] - p[0], o[:, 1] - p[1])
        n += int(((d < 2.2) & (o[:, 2] > p[2] + 1.0)).sum())
    return n

CORE_DS2 = [32, 35, 36, 43, 46, 47]
CORE_DS1 = [3, 6, 9, 13, 17]
RGR      = [66, 67, 68]
def sidechain(seg, resids):
    q = ' '.join(str(r) for r in resids)
    return u.select_atoms(f'segid {seg} and resid {q} and not name N C O HN HA* H')

# ---- view looking straight into the minor groove at the AT-hook ---------
def groove_view():
    g = u.select_atoms('segid PROC and resid 68 and name CZ').positions[0]
    c1 = dna.select_atoms("name C1'")
    near = c1.positions[np.linalg.norm(c1.positions - g, axis=1) < 16]
    a = np.linalg.svd(near - near.mean(0))[2][0]
    if np.dot(a, e1) < 0: a = -a
    p0 = near.mean(0) + a * np.dot(g - near.mean(0), a)   # axis point beside the motif
    n = g - p0; n -= a * np.dot(n, a); n /= np.linalg.norm(n)
    R = np.vstack([a, np.cross(n, a), n])
    if np.linalg.det(R) < 0: R = np.vstack([a, -np.cross(n, a), n])
    return R

SPEC = {
 'DS2':    dict(title='DS2 interface (protomers A\u2013B)',
                sticks=[('PROA', CORE_DS2), ('PROB', CORE_DS2)], context='segid PROA PROB',
                rot='same', pad=9.5),
 'DS1':    dict(title='DS1 interface (protomers B\u2013C)',
                sticks=[('PROB', CORE_DS1), ('PROC', CORE_DS1)], context='segid PROB PROC',
                rot='fixed', angles=(-21.0, 0.0), pad=6.0),
 'RGR':    dict(title='AT-hook-like motif of protomer C',
                sticks=[('PROC', RGR)], context='segid PROC or nucleic',
                rot='same', pad=6.0, dnar=13),
 'DS2_90': dict(title='DS2 interface,\nrotated 90\u00b0 about the DNA axis',
                sticks=[('PROA', CORE_DS2), ('PROB', CORE_DS2)], context='segid PROA PROB',
                rot='about_dna', pad=6.0),
 'RGR_90': dict(title='AT-hook-like motif,\nlooking into the minor groove',
                sticks=[('PROC', RGR)], context='segid PROC or nucleic',
                rot='groove', pad=6.0, dnar=11),
}

def stick_group(spec):
    ag = u.select_atoms('index -1')
    for s, r in spec['sticks']: ag = ag + sidechain(s, r)
    return ag

def spread(R, spec):
    cents = [sidechain(s, [r]).center_of_geometry()
             for s, rs in spec['sticks'] for r in rs if len(sidechain(s, [r]))]
    c = (np.array(cents) - C) @ R.T
    return min(np.hypot(*(c[i, :2] - c[j, :2]))
               for i, j in itertools.combinations(range(len(c)), 2))

out = {'R0': R0.tolist(), 'C': C.tolist(), 'regions': {}}
for key, spec in SPEC.items():
    ag = stick_group(spec)
    if spec['rot'] == 'same':
        R = R0
    elif spec['rot'] == 'groove':
        R = groove_view()
    elif spec['rot'] == 'fixed':
        ty, tx = spec['angles']
        R = Rx(np.radians(tx)) @ Ry(np.radians(ty)) @ R0
        print(f'  {key}: fixed rotation {ty:+.0f}/{tx:+.0f} deg about the vertical and horizontal '
              f'axes of the overview, min side-chain separation {spread(R0, spec):.1f} -> {spread(R, spec):.1f} A')
    elif spec['rot'] == 'about_dna':
        cand = {s: Rx(np.radians(s * 90)) @ R0 for s in (+1, -1)}
        occ = {s: occlusion(Rm, ag) for s, Rm in cand.items()}
        s = min(occ, key=occ.get); R = cand[s]
        print(f'  {key}: rotation {s*90:+d} deg about the DNA axis '
              f'(occluding atoms {occ[s]} vs {occ[-s]} the other way)')
    else:
        best, R = -1e9, R0
        for ty in np.radians(np.arange(-25, 25.1, 2)):
            for tx in np.radians(np.arange(-15, 15.1, 2)):
                Rt = Rx(tx) @ Ry(ty) @ R0
                sc = spread(Rt, spec) - 0.010 * (abs(np.degrees(ty)) + abs(np.degrees(tx)))
                if sc > best: best, R, ang = sc, Rt, (np.degrees(ty), np.degrees(tx))
        print(f'  {key}: de-clutter rotation {ang[0]:+.0f}/{ang[1]:+.0f} deg, '
              f'min side-chain separation {spread(R0, spec):.1f} -> {spread(R, spec):.1f} A')
    sc = (ag.positions - C) @ R.T
    cen_s = (sc.max(0) + sc.min(0)) / 2.0
    ext = np.ptp(sc, axis=0)[:2] / 2.0
    hx = max(ext[0] + spec['pad'], 7.0); hy = max(ext[1] + spec['pad'], 7.0)
    hy = max(hy, hx / 1.9); hx = max(hx, hy * 0.75)
    labels = [{'seg': seg, 'resid': int(r),
               'text': f"{mda.lib.util.convert_aa_code(sidechain(seg,[r]).resnames[0])}{r}",
               'world': sidechain(seg, [r]).center_of_geometry().tolist()}
              for seg, rs in spec['sticks'] for r in rs if len(sidechain(seg, [r]))]
    dna_sel = 'nucleic'
    if 'nucleic' in spec['context']:
        near = u.select_atoms(f"nucleic and around {spec.get('dnar',13)} group gsel", gsel=ag)
        rid = sorted(set(zip(near.segids, near.resids)))
        dna_sel = ' or '.join(f'(segid {sg} and resid ' +
                              ' '.join(str(r) for s_, r in rid if s_ == sg) + ')'
                              for sg in sorted(set(s_ for s_, _ in rid)))
    out['regions'][key] = {'title': spec['title'], 'R': R.tolist(), 'dna_sel': dna_sel,
                           'center_world': (C + cen_s @ R).tolist(),
                           'half_x': float(hx), 'half_y': float(hy), 'labels': labels,
                           'sticks_sel': ' or '.join(f"(segid {s} and resid {' '.join(map(str,r))})"
                                                     for s, r in spec['sticks']),
                           'context': spec['context']}

def xspan(key):
    r = out['regions'][key]
    c = (np.array(r['center_world']) - C) @ R0.T
    return c[0] - r['half_x'], c[0] + r['half_x']
a0, a1 = xspan('DS2'); b0, b1 = xspan('DS1')
if a1 + 1.5 > b0:
    over = (a1 + 1.5 - b0) / 2
    for key in ('DS2', 'DS1'):
        r = out['regions'][key]
        need = max(np.ptp(((stick_group(SPEC[key]).positions - C) @ np.array(r['R']).T)[:, 0]) / 2 + 1.0, 7.0)
        r['half_x'] = float(max(r['half_x'] - over, need))

# ---- DNA annotation for panel A ----------------------------------------
pairs = []
ra = sorted(set(dna.select_atoms('segid DNAA').resids))
rb = sorted(set(dna.select_atoms('segid DNAB').resids))
for i, r in enumerate(ra):
    a_ = u.select_atoms(f"segid DNAA and resid {r}")
    b_ = u.select_atoms(f"segid DNAB and resid {rb[len(rb)-1-i]}")
    pairs.append({'i': i,
                  'top': BASE[a_.resnames[0]], 'bottom': BASE[b_.resnames[0]],
                  'top_resid': int(r), 'bottom_resid': int(rb[len(rb)-1-i]),
                  'mid': ((a_.select_atoms("name C1'").positions[0]
                           + b_.select_atoms("name C1'").positions[0]) / 2).tolist()})
def term(seg, resid, which):
    a_ = u.select_atoms(f"segid {seg} and resid {resid}")
    nm = "P" if which == "5'" else "O3'"
    s = a_.select_atoms(f"name {nm}")
    return (s if len(s) else a_).center_of_geometry().tolist()
out['dna'] = {'pairs': pairs,
              'termini': [{'text': "5'", 'world': term('DNAA', ra[0], "5'")},
                          {'text': "3'", 'world': term('DNAA', ra[-1], "3'")},
                          {'text': "5'", 'world': term('DNAB', rb[0], "5'")},
                          {'text': "3'", 'world': term('DNAB', rb[-1], "3'")}]}
print('  strand A 5\'->3\':', ''.join(p['top'] for p in pairs))

S = (solute.positions - C) @ R0.T
out['overview'] = {'R': R0.tolist(), 'center_world': C.tolist(),
                   'half_x': float(np.ptp(S[:, 0]) / 2 + 6), 'half_y': float(np.ptp(S[:, 1]) / 2 + 6)}
json.dump(out, open('geom.json', 'w'), indent=1)
for k, r in out['regions'].items():
    print(f'{k}: field +-{r["half_x"]:.1f} x {r["half_y"]:.1f} A, {len(r["labels"])} labels')
