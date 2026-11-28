# -*- coding: utf-8 -*-
"""Read a VMD visualization state and recover the Figure A panel camera.

VMD composes the view as  M = global . scale . rotate . center  acting on world
coordinates, and its orthographic window shows a half-height of display_height/4
in those transformed units.  So from the four matrices:

    linear part L = sigma * R        (sigma uniform, R a rotation)
    panel centre  = M^-1 (0,0,0)     (the world point drawn at the image centre)
    field half-height hy = (display_height/4) / sigma

The window aspect is not stored in a state file, so the panel's existing
hx:hy ratio is kept and hx follows from hy.
"""
import json, re, sys
import numpy as np

def _mats(txt):
    """the four 4x4 matrices, from either save_state or an exported state"""
    m = re.search(r'set viewpoints\([^)]*\)\s*\{(.*?)\n', txt, re.S)
    if m:
        nums = [float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', m.group(1))]
        if len(nums) >= 64:
            a = np.array(nums[:64]).reshape(4, 4, 4)
            return {k: a[i] for i, k in enumerate(
                ('center_matrix', 'rotate_matrix', 'scale_matrix', 'global_matrix'))}
    out = {}
    for k in ('center_matrix', 'rotate_matrix', 'scale_matrix', 'global_matrix'):
        m = re.search(r'molinfo \S+ set %s\s*\{(.*?)\}\s*\n' % k, txt, re.S)
        if not m:
            raise ValueError('no %s in state file' % k)
        nums = [float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', m.group(1))]
        out[k] = np.array(nums[:16]).reshape(4, 4)
    return out

def read_state(path, aspect=None):
    txt = open(path).read()
    M4 = _mats(txt)
    M = M4['global_matrix'] @ M4['scale_matrix'] @ M4['rotate_matrix'] @ M4['center_matrix']
    L = M[:3, :3]
    sigma = float(abs(np.linalg.det(L)) ** (1.0 / 3.0))
    R = L / sigma
    orth = float(np.abs(R @ R.T - np.eye(3)).max())
    if orth > 1e-4:
        raise ValueError('the view matrix is not a rotation times a uniform scale '
                         '(residual %.2e): a non-uniform scale cannot be used for a panel' % orth)
    if np.linalg.det(R) < 0:
        raise ValueError('the view matrix mirrors the structure')
    centre = (np.linalg.inv(M) @ np.array([0.0, 0.0, 0.0, 1.0]))[:3]
    h = re.search(r'display height\s+([\d.eE+-]+)', txt)
    height = float(h.group(1)) if h else 6.0
    pr = re.search(r'display projection\s+(\w+)', txt)
    proj = pr.group(1) if pr else 'Orthographic'
    hy = (height / 4.0) / sigma
    # a panel shape can be requested with a comment line:  # aspect 3:2
    ar = re.search(r'#\s*aspect\s+([\d.]+)\s*[:x/]\s*([\d.]+)', txt)
    if ar:
        aspect = float(ar.group(1)) / float(ar.group(2))
    return dict(R=R.tolist(), centre=centre.tolist(), sigma=sigma, height=height,
                projection=proj, half_y=float(hy),
                half_x=float(hy * aspect) if aspect else None)

if __name__ == '__main__':
    G = json.load(open('geom.json'))
    for path in sys.argv[1:]:
        key = path.split('/')[-1].split('.')[0]
        ref = G['regions'][key] if key in G['regions'] else G['overview']
        s = read_state(path, aspect=ref['half_x'] / ref['half_y'])
        dc = np.abs(np.array(s['centre']) - np.array(ref['center_world'])).max()
        dR = np.abs(np.array(s['R']) - np.array(ref['R'])).max()
        print('%-9s  dcentre %.3e A  dR %.3e  hy %.3f vs %.3f  proj %s'
              % (key, dc, dR, s['half_y'], ref['half_y'], s['projection']))
