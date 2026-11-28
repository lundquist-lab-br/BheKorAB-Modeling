# -*- coding: utf-8 -*-
"""Render Figure Z panels with an explicitly controlled camera (see geom.py)."""
import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import json, os, re, subprocess, sys
import numpy as np

VMD = _os.path.join(KORAB_VMD, "vmd_MACOSXARM64")
TAC = _os.path.join(KORAB_VMD, "tachyon_MACOSXARM64")
G = json.load(open('geom.json'))
QUICK = '--quick' in sys.argv
ONLY = [a.split('=', 1)[1] for a in sys.argv if a.startswith('--only=')]

# ---- panel views supplied as VMD visualization states --------------------
# Drop a file states_in/<panel>.vmd (saved from the GUI with File > Save
# Visualization State) and that panel takes its camera AND its representations
# from the state instead of from geom.py.  state_export.py writes the starting
# states; state_import.py recovers the camera.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import state_import
STATE_DIR = 'states_in'
STATES = {}
for _k, _r in list(G['regions'].items()) + [('overview', G['overview'])]:
    _f = os.path.join(STATE_DIR, _k + '.vmd')
    if not os.path.exists(_f):
        continue
    _s = state_import.read_state(_f, aspect=_r['half_x'] / _r['half_y'])
    if _s['projection'].lower().startswith('persp'):
        print('  %s: state uses a perspective projection; labels can only be placed on an '
              'orthographic view, so this state is ignored' % _k)
        continue
    _r['R'] = _s['R']; _r['center_world'] = _s['centre']
    _r['half_x'] = _s['half_x']; _r['half_y'] = _s['half_y']
    STATES[_k] = _f
    print('  %s: camera and representations taken from %s (field +-%.1f x %.1f A)'
          % (_k, _f, _s['half_x'], _s['half_y']))

def state_block(key):
    """source the supplied state, then restore the secondary structure codes"""
    txt = open(STATES[key]).read()
    pdb = os.path.abspath('korb_cis_eq_end.pdb')
    txt = re.sub(r'^(mol new\s+)(\{[^}]*\}|\S+)', lambda m: m.group(1) + pdb, txt, flags=re.M)
    txt = re.sub(r'^\s*cd\s+.*$', '', txt, flags=re.M)
    txt = re.sub(r'^\s*(quit|exit)\s*$', '', txt, flags=re.M)
    local = os.path.join('tmp', 'state_%s_local.tcl' % key)
    open(local, 'w').write(txt)
    return (['mol delete all', 'source %s' % local] + sstcl +
            ['set nr [molinfo top get numreps]',
             'for {set i 0} {$i < $nr} {incr i} {',
             '  mol modstyle $i top [lindex [molinfo top get "{rep $i}"] 0]', '}'])
PPA_A  = 8  if QUICK else 34        # pixels per Angstrom, overview
PPA_Z  = 20 if QUICK else 80        # pixels per Angstrom, zoom panels
AA     = 4  if QUICK else 24
STICK_R = 0.26
SKY    = 0.45

CHAIN = {'PROA': (20, (0.122, 0.467, 0.706)),
         'PROB': (21, (0.902, 0.624, 0.137)),
         'PROC': (22, (0.106, 0.620, 0.467)),
         'PROD': (23, (0.843, 0.471, 0.620))}
DNA_CID = 15
BASE_CID = {'ADE': 25, 'THY': 26, 'GUA': 27, 'CYT': 28}
BASE_RGB = {'ADE': (0.31, 0.35, 0.71), 'THY': (0.55, 0.59, 0.85),
            'GUA': (0.24, 0.49, 0.67), 'CYT': (0.69, 0.73, 0.90)}
                                   # VMD iceblue

def mat(m):
    return '{' + ' '.join('{' + ' '.join(f'{v:.8f}' for v in row) + '}' for row in m) + '}'

def view_block(centre, R):
    cm = np.eye(4); cm[:3, 3] = -np.asarray(centre)
    rm = np.eye(4); rm[:3, :3] = np.asarray(R)
    return (f'molinfo top set center_matrix {{{mat(cm)}}}\n'
            f'molinfo top set rotate_matrix {{{mat(rm)}}}\n'
            f'molinfo top set scale_matrix  {{{mat(np.eye(4))}}}\n'
            f'molinfo top set global_matrix {{{mat(np.eye(4))}}}\n')

SS = json.load(open('ss.json'))
sstcl = []
for _seg, _d in SS.items():
    for _code, _resids in _d.items():
        sstcl.append('set s [atomselect top "segid %s and resid %s"]'
                     % (_seg, ' '.join(str(r) for r in _resids)))
        sstcl.append('${s} set structure %s' % _code)
        sstcl.append('${s} delete')

panels = {}
tcl = ['mol new korb_cis_eq_end.pdb type pdb waitfor all', 'mol delrep 0 top',
       'display projection Orthographic', 'display depthcue off', 'display culling off',
       'display nearclip set 0.001', 'display farclip set 10000',
       'axes location Off', 'color Display Background white',
       'material change ambient AOChalky 0.08', 'material change diffuse AOChalky 1.00',
       'material change specular AOChalky 0.12', 'material change shininess AOChalky 0.40',
       # side-chain carbons in a neutral grey: the default cyan reads as chain C's green
       'color change rgb 6 0.38 0.38 0.40', 'color Name C silver'] + sstcl
for seg, (cid, rgb) in CHAIN.items():
    tcl.append(f'color change rgb {cid} {rgb[0]} {rgb[1]} {rgb[2]}')
for rn, cid in BASE_CID.items():
    g = BASE_RGB[rn]
    tcl.append(f'color change rgb {cid} {g[0]} {g[1]} {g[2]}')

def add_rep(style, sel, colour, material='AOChalky'):
    return [f'mol representation {style}', f'mol color {colour}',
            f'mol selection {{{sel}}}', f'mol material {material}', 'mol addrep top']

def clear_reps():
    return ['set nr [molinfo top get numreps]',
            'for {set i [expr $nr-1]} {$i >= 0} {incr i -1} {mol delrep $i top}']

# NewCartoon params: thickness, resolution, aspect ratio, spline (0 = B-spline)
CARTOON = 'NewCartoon 0.30 24.0 4.1 0'
DNA_BACKBONE = 'NewCartoon 0.16 24.0 3.87 0'
DNA_BASES = 'Licorice 0.22 30.0 30.0'
DNA_BASE_SEL = 'nucleic and not backbone and noh'

def dna_reps(sel='nucleic'):
    # single ice-blue for backbone and bases: the per-base-type colours were not
    # distinguishable at figure scale, so they were reverted
    return (add_rep(DNA_BACKBONE, f'({sel}) and backbone', f'ColorID {DNA_CID}')
            + add_rep(DNA_BASES, f'({sel}) and not backbone and noh', f'ColorID {DNA_CID}'))

# ---------------- overview ------------------------------------------------
ov = G['overview']
hx, hy = ov['half_x'], ov['half_y']
panels['overview'] = dict(W=int(round(2*hx*PPA_A)), H=int(round(2*hy*PPA_A)), ppa=PPA_A,
                          centre=ov['center_world'], hx=hx, hy=hy, R=ov['R'])
if 'overview' in STATES:
    tcl += state_block('overview')
else:
    tcl += clear_reps()
    for seg, (cid, _) in CHAIN.items():
        tcl += add_rep(CARTOON, f'segid {seg}', f'ColorID {cid}')
    tcl += dna_reps()
tcl.append('graphics top delete all')
tcl.append(view_block(ov['center_world'], ov['R']))
tcl.append('render Tachyon scene_overview.dat')

# ---------------- zoom panels --------------------------------------------
for key, reg in G['regions'].items():
    if ONLY and key not in ONLY:
        continue
    hx, hy = reg['half_x'], reg['half_y']
    panels[key] = dict(W=int(round(2*hx*PPA_Z)), H=int(round(2*hy*PPA_Z)), ppa=PPA_Z,
                       centre=reg['center_world'], hx=hx, hy=hy, R=reg['R'])
    if key in STATES:
        tcl += state_block(key)
    else:
        tcl += clear_reps()
        ctx = reg['context']
        for seg, (cid, _) in CHAIN.items():
            if seg in ctx:
                tcl += add_rep(CARTOON, f'segid {seg}', f'ColorID {cid}')
        if 'nucleic' in ctx:
            tcl += dna_reps(reg.get('dna_sel', 'nucleic'))
        tcl += add_rep(f'Licorice {STICK_R} 30.0 30.0', f"({reg['sticks_sel']}) and noh", 'Name')
    tcl.append('graphics top delete all')
    tcl.append(view_block(reg['center_world'], reg['R']))
    tcl.append(f'render Tachyon scene_{key}.dat')

# ---------------- marker pass (camera check) ------------------------------
checks = {}
for name, p in panels.items():
    cen = np.array(p['centre']); R = np.array(p['R'])
    pts = [cen, cen + 0.5*p['hx']*R[0], cen + 0.5*p['hy']*R[1]]
    checks[name] = [q.tolist() for q in pts]
    tcl += clear_reps()
    tcl.append('graphics top delete all')
    for col, q in zip((1, 7, 0), pts):
        tcl.append(f'graphics top color {col}')
        tcl.append('graphics top sphere {%.4f %.4f %.4f} radius %.3f resolution 30'
                   % (q[0], q[1], q[2], max(p['hx']*0.02, 0.15)))
    tcl.append(view_block(p['centre'], p['R']))
    tcl.append(f'render Tachyon marker_{name}.dat')
tcl.append('quit')
open('scene.tcl', 'w').write('\n'.join(tcl) + '\n')
json.dump(G, open('geom.json', 'w'), indent=1)
if ONLY and os.path.exists('panels.json'):      # keep the panels this run skipped
    _prev = json.load(open('panels.json'))
    _p = dict(_prev['panels']); _p.update(panels); panels = _p
    _c = dict(_prev['checks']); _c.update(checks); checks = _c
json.dump({'panels': panels, 'checks': checks,
           'base_rgb': {k: '#%02X%02X%02X' % tuple(int(round(255*c)) for c in v)
                        for k, v in BASE_RGB.items()}}, open('panels.json', 'w'), indent=1)

print('running VMD ...', flush=True)
r = subprocess.run([VMD, '-dispdev', 'text', '-e', 'scene.tcl'], capture_output=True, text=True)
if r.returncode != 0:
    print(r.stdout[-3000:]); sys.exit(1)
for line in r.stdout.splitlines():
    if 'ERROR' in line: print('  VMD:', line)

def shoot(dat, out, W, H, hy, aa, skylight=True):
    s = open(dat).read()
    s = re.sub(r'Resolution \d+ \d+', f'Resolution {W} {H}', s)
    s = re.sub(r'  Zoom [\d.eE+-]+', f'  Zoom {0.5/hy:.10f}', s)
    s = re.sub(r'  Aspectratio [\d.eE+-]+', '  Aspectratio 1.0', s)
    s = re.sub(r'  Center\s+[-\d.eE+ ]+\n', '  Center  0 0 -500\n', s, count=1)
    s = re.sub(r'  Viewdir\s+[-\d.eE+ ]+\n', '  Viewdir 0 0 1\n', s, count=1)
    s = re.sub(r'  Updir\s+[-\d.eE+ ]+\n', '  Updir   0 1 0\n', s, count=1)
    open('_r.dat', 'w').write(s)
    cmd = [TAC, '_r.dat', '-res', str(W), str(H), '-aasamples', str(aa),
           '-o', out, '-format', 'TARGA']
    if skylight: cmd += ['-auto_skylight', str(SKY), '-skylight_samples', '12' if QUICK else '64']
    q = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(out):
        print(q.stdout[-2000:], q.stderr[-2000:]); sys.exit(1)

from PIL import Image
for name, p in panels.items():
    shoot(f'scene_{name}.dat', f'{name}.tga', p['W'], p['H'], p['hy'], AA)
    Image.open(f'{name}.tga').convert('RGB').save(f'{name}.png')
    shoot(f'marker_{name}.dat', f'markers_{name}.tga', p['W'], p['H'], p['hy'], 4, skylight=False)
    print(f'  {name}: {p["W"]}x{p["H"]} px, {p["ppa"]} px/A', flush=True)
print('done')
