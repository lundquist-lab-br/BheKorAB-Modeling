# -*- coding: utf-8 -*-
"""Write one VMD visualization state per Figure A panel.

Each file reproduces exactly what render.py draws for that panel, including the
camera, so the view can be adjusted in the VMD GUI and saved back out with
File > Save Visualization State.  state_import.py reads the saved file.

The scene is taken from scene.tcl, which render.py writes, so the states can
never drift from the figure.  Run render.py at least once first.
"""
import json, os, re, shutil, sys

OUT = 'states_out'
MAXPX = 1000.0          # longest window side asked for on screen

G = json.load(open('geom.json'))
panels = json.load(open('panels.json'))['panels']
tcl = open('scene.tcl').read().splitlines()

# scene.tcl is: header, then one block per panel ending in `render Tachyon scene_<key>.dat`,
# then the marker pass.  Split it back into those pieces.
blocks, head, cur, key = {}, [], [], None
for line in tcl:
    m = re.match(r'render Tachyon scene_(\w+)\.dat', line)
    if m:
        blocks[m.group(1)] = cur
        cur = []
        continue
    if re.match(r'^set nr \[molinfo top get numreps\]', line) and key is None:
        head, cur, key = cur, [line], 'started'
        continue
    cur.append(line)
assert blocks, 'no panel blocks found in scene.tcl'

def mat(m):
    return '{' + ' '.join('{' + ' '.join('%.8f' % v for v in row) + '}' for row in m) + '}'

def view(centre, R, sigma):
    cm = [[1,0,0,-centre[0]], [0,1,0,-centre[1]], [0,0,1,-centre[2]], [0,0,0,1]]
    rm = [list(R[0])+[0], list(R[1])+[0], list(R[2])+[0], [0,0,0,1]]
    sm = [[sigma,0,0,0], [0,sigma,0,0], [0,0,sigma,0], [0,0,0,1]]
    gm = [[1,0,0,0], [0,1,0,0], [0,0,1,0], [0,0,0,1]]
    return ('molinfo top set center_matrix {%s}\nmolinfo top set rotate_matrix {%s}\n'
            'molinfo top set scale_matrix  {%s}\nmolinfo top set global_matrix {%s}'
            % (mat(cm), mat(rm), mat(sm), mat(gm)))

os.makedirs(OUT, exist_ok=True)
shutil.copy('korb_cis_eq_end.pdb', os.path.join(OUT, 'korb_cis_eq_end.pdb'))
HEIGHT = 6.0            # VMD display height; half-height shown = HEIGHT/4 scene units

written = []
for key, blk in blocks.items():
    p = panels[key]
    sigma = (HEIGHT / 4.0) / p['hy']                 # so the window frames the panel field
    ar = p['hx'] / p['hy']
    w = MAXPX if ar >= 1 else MAXPX * ar
    h = w / ar
    body = [l for l in head + blk if not l.startswith('molinfo top set ')]
    body = [l for l in body if 'render Tachyon' not in l and l.strip() != 'quit']
    txt = ['# Figure A, panel %s: %s' % (key, G['regions'].get(key, {}).get('title', 'overview')),
           '# Adjust the view, then File > Save Visualization State.',
           '# Keep korb_cis_eq_end.pdb in the same folder as this file.',
           '# the structure is loaded from the folder holding this file, so that VMD keeps',
           '# a full path for it and Save Visualization State records it correctly',
           'set korbpdb [file join [file dirname [file normalize [info script]]] korb_cis_eq_end.pdb]',
           ''] + [re.sub(r'^mol new\s+\S+', 'mol new $korbpdb', l) for l in body] + [
           '',
           'display projection Orthographic',
           'display height %.6f' % HEIGHT,
           '# window shaped like the panel; skipped when VMD runs without a GUI',
           'if {[info exists tk_version]} { display resize %d %d }' % (round(w), round(h)),
           '',
           '# camera: centre %s, field +-%.1f x %.1f A' % (
               ' '.join('%.2f' % v for v in p['centre']), p['hx'], p['hy']),
           view(p['centre'], p['R'], sigma),
           '']
    f = os.path.join(OUT, '%s.vmd' % key)
    open(f, 'w').write('\n'.join(txt))
    written.append((key, f, sigma, p['hx'], p['hy'], round(w), round(h)))

for key, f, s, hx, hy, w, h in written:
    print('%-9s scale %.5f  field +-%.1f x %.1f A  window %dx%d' % (key, s, hx, hy, w, h))
