# -*- coding: utf-8 -*-
"""Assemble Figure Z."""
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from matplotlib.image import imread
from PIL import Image

G = json.load(open('geom.json')); P = json.load(open('panels.json'))
panels, checks = P['panels'], P['checks']
SEQ_COL = '#3B3B5C'
CHAIN_RGB = {'PROA': '#1F77B4', 'PROB': '#D4901A', 'PROC': '#12836A', 'PROD': '#D7789E'}
DNA_GREY = '#7C7CA8'
ROW1 = ['DS2', 'DS1', 'RGR']
ROW2 = ['DS2_90', 'RGR_90']
LETTER = {'DS2': 'B', 'DS1': 'C', 'RGR': 'D', 'DS2_90': 'E', 'RGR_90': 'F'}

def project(name, world):
    p = panels[name]; R = np.array(p['R'])
    s = (np.atleast_2d(world) - np.array(p['centre'])) @ R.T
    return np.column_stack([((p['W'] - 1) / 2 + p['ppa'] * s[:, 0]) / p['W'],
                            1 - ((p['H'] - 1) / 2 - p['ppa'] * s[:, 1]) / p['H']])

worst = 0.0
for name, pts in checks.items():
    im = np.array(Image.open(f'markers_{name}.tga').convert('RGB')).astype(int)
    p = panels[name]
    for rgb, q in zip(((255, 0, 0), (0, 255, 0), (0, 0, 255)), pts):
        m = np.abs(im - np.array(rgb)).sum(2) < 200
        if m.sum() == 0: continue
        ys, xs = np.nonzero(m); f = project(name, q)[0]
        worst = max(worst, np.hypot(xs.mean() - f[0]*p['W'], ys.mean() - (1-f[1])*p['H']))
print(f'camera check: worst marker error {worst:.2f} px')
assert worst < 3.0

W, H = 7.2, 7.9
fig = plt.figure(figsize=(W, H))
mpl.rcParams.update({'font.family': 'sans-serif', 'font.size': 8, 'pdf.fonttype': 42,
                     'svg.fonttype': 'none'})
ACC = '#444444'
L, Rr = 0.085, 0.965
gap = 0.034
TITLE_FS = 6.2

def row_height(keys, avail):
    asp = [panels[k]['W'] / panels[k]['H'] for k in keys]
    return (avail - gap * (len(keys) - 1)) / sum(asp) * (W / H)

def row(keys, y, avail, centre=False):
    asp = [panels[k]['W'] / panels[k]['H'] for k in keys]
    ph = row_height(keys, avail)
    widths = [a * ph * (H / W) for a in asp]
    axs = {}
    x = L + (Rr - L - (sum(widths) + gap * (len(keys) - 1))) / 2 if centre else L
    for k, wd in zip(keys, widths):
        ax = fig.add_axes([x, y, wd, ph]); axs[k] = ax
        ax.imshow(imread(f'{k}.png')); ax.set_xticks([]); ax.set_yticks([])
        for s_ in ax.spines.values(): s_.set_edgecolor(ACC); s_.set_linewidth(0.9)
        bb = ax.get_position()
        fig.text(bb.x0 - 0.011, bb.y1, LETTER[k], fontsize=10, fontweight='bold',
                 va='top', ha='right', zorder=8)
        ax.text(0.5, -0.035, G['regions'][k]['title'], transform=ax.transAxes,
                fontsize=TITLE_FS, ha='center', va='top', color='0.15')
        x += wd + gap
    return axs, ph

# lay out from the top: sequence strip, overview, connector gap, two panel rows
SEQ_SPACE, CONN_GAP, TITLE_GAP = 0.075, 0.030, 0.062
ov = panels['overview']
ov_w = Rr - L
ov_h = ov_w * (W / H) * ov['H'] / ov['W']
ov_y = 1.0 - SEQ_SPACE - ov_h
h1 = row_height(ROW1, Rr - L)
h2 = row_height(ROW2, (Rr - L) * 0.62)
row1_y = ov_y - CONN_GAP - h1
row2_y = row1_y - TITLE_GAP - h2
ax_ov = fig.add_axes([L, ov_y, ov_w, ov_h])
ax_ov.imshow(imread('overview.png')); ax_ov.set_xticks([]); ax_ov.set_yticks([])
for s_ in ax_ov.spines.values(): s_.set_visible(False)
fig.text(L - 0.011, ov_y + ov_h, 'A', fontsize=10, fontweight='bold',
         va='top', ha='right')
axs2, _ = row(ROW2, row2_y, (Rr - L) * 0.62, centre=True)
axs1, _ = row(ROW1, row1_y, Rr - L)
axs = {**axs1, **axs2}
print(f'layout: overview {ov_y:.3f}-{ov_y+ov_h:.3f}, row1 {row1_y:.3f}-{row1_y+h1:.3f}, '
      f'row2 {row2_y:.3f}-{row2_y+h2:.3f}')

# ---- inset boxes, connected corner to corner ----------------------------
for k in ROW1:
    p = panels[k]; cen = np.array(p['centre']); Rk = np.array(p['R'])
    corners = np.array([cen + sx*p['hx']*Rk[0] + sy*p['hy']*Rk[1]
                        for sx, sy in ((-1,-1),(1,-1),(1,1),(-1,1))])
    f = project('overview', corners)
    x0, y0 = f[:,0].min(), f[:,1].min()
    bw, bh = np.ptp(f[:,0]), np.ptp(f[:,1])
    ax_ov.add_patch(Rectangle((x0, y0), bw, bh, transform=ax_ov.transAxes,
                              fill=False, ec=ACC, lw=0.9, zorder=5))
    for cx, tx in ((x0, 0.0), (x0 + bw, 1.0)):
        fig.add_artist(ConnectionPatch(xyA=(cx, y0), coordsA=ax_ov.transAxes,
                                       xyB=(tx, 1.0), coordsB=axs[k].transAxes,
                                       color=ACC, lw=0.6, ls=(0, (3, 2)), zorder=1))

# ---- 'Chain X' labels, each beside its own protomer ---------------------
from scipy.ndimage import distance_transform_edt
_im = np.array(Image.open('overview.png').convert('RGB')).astype(float)/255.
_h, _w, _ = _im.shape
_n = _im/np.maximum(_im.max(2, keepdims=True), 1e-6)
_chain_mask = {}
for _ch, _rgb in (('A', (0.122,0.467,0.706)), ('B', (0.902,0.624,0.137)),
                  ('C', (0.106,0.620,0.467)), ('D', (0.843,0.471,0.620))):
    _cn = np.array(_rgb)/max(_rgb)
    _chain_mask[_ch] = (np.abs(_n-_cn).sum(2) < 0.25) & (_im.max(2) > 0.15)
_ink = (255 - np.array(Image.open('overview.png').convert('RGB')).astype(int)).sum(2) > 45
_dist = {c: distance_transform_edt(~m) for c, m in _chain_mask.items()}
_bbs = []
for _k in ROW1:
    _p = panels[_k]; _cen = np.array(_p['centre']); _Rk = np.array(_p['R'])
    _co = np.array([_cen + sx*_p['hx']*_Rk[0] + sy*_p['hy']*_Rk[1]
                    for sx, sy in ((-1,-1),(1,-1),(1,1),(-1,1))])
    _f = project('overview', _co)
    _bbs.append((_f[:,0].min(), _f[:,0].max(), _f[:,1].min(), _f[:,1].max()))
_FS = 7.6
_bb_ov = ax_ov.get_position()
_pw_in, _ph_in = _bb_ov.width*W, _bb_ov.height*H

# leader lines from the inset boxes, in overview-axes fractions, so that a label
# is never placed on top of one
_LEAD = []
for _k in ROW1:
    _p = panels[_k]; _cen = np.array(_p['centre']); _Rk = np.array(_p['R'])
    _co = np.array([_cen + sx*_p['hx']*_Rk[0] + sy*_p['hy']*_Rk[1]
                    for sx, sy in ((-1,-1),(1,-1),(1,1),(-1,1))])
    _f = project('overview', _co)
    _bx0, _bx1, _by0 = _f[:,0].min(), _f[:,0].max(), _f[:,1].min()
    _bbp = axs[_k].get_position()
    for _cx, _tx in ((_bx0, 0.0), (_bx1, 1.0)):
        _x2 = ((_bbp.x0 + _tx*_bbp.width) - _bb_ov.x0)/_bb_ov.width
        _y2 = (_bbp.y1 - _bb_ov.y0)/_bb_ov.height
        _LEAD.append(((_cx, _by0), (_x2, _y2)))

def _seg_box(p0, p1, c, half):
    lo = (c[0]-half[0], c[1]-half[1]); hi = (c[0]+half[0], c[1]+half[1])
    t0, t1 = 0.0, 1.0
    for _k2 in (0, 1):
        d = p1[_k2]-p0[_k2]
        if abs(d) < 1e-12:
            if p0[_k2] < lo[_k2] or p0[_k2] > hi[_k2]: return False
            continue
        a = (lo[_k2]-p0[_k2])/d; b = (hi[_k2]-p0[_k2])/d
        if a > b: a, b = b, a
        t0 = max(t0, a); t1 = min(t1, b)
        if t0 > t1: return False
    return True

_FXMIN = {'A': 0.0, 'B': 0.0, 'C': 0.0, 'D': 0.0}
_placed = []
def _search(_ch, _hx, _hy):
    _best, _bd = None, 1e9
    for _fy in np.arange(0.02, 0.99, 0.012):
        for _fx in np.arange(0.02, 0.99, 0.008):
            if _fx < _FXMIN[_ch]: continue
            if any(_seg_box(_a, _b, (_fx, _fy), (_hx+0.010, _hy+0.012)) for _a, _b in _LEAD): continue
            if not (_hx+0.004 < _fx < 1-_hx-0.004 and _hy+0.004 < _fy < 1-_hy-0.004): continue
            _x0 = int((_fx-_hx-0.012)*_w); _x1 = int((_fx+_hx+0.012)*_w)
            _y0 = int((1-_fy-_hy-0.020)*_h); _y1 = int((1-_fy+_hy+0.020)*_h)
            if _ink[max(0,_y0):_y1, max(0,_x0):_x1].any(): continue
            if any(bx0-_hx < _fx < bx1+_hx and by0-_hy < _fy < by1+_hy for bx0,bx1,by0,by1 in _bbs): continue
            if any(abs(_fx-px) < _hx+phx+0.01 and abs(_fy-py) < _hy+phy+0.01
                   for px,py,phx,phy in _placed): continue
            _px, _py = int(_fx*_w), int((1-_fy)*_h)
            _own = _dist[_ch][_py, _px]
            _oth = min(_dist[o][_py, _px] for o in _dist if o != _ch)
            if _own > _oth: continue
            if _own < _bd: _bd, _best = _own, (_fx, _fy)
    return _best, _bd

for _ch in ('A', 'B', 'C', 'D'):
    _txt = 'Chain ' + _ch
    _hx = (len(_txt)*0.60*_FS/72)/_pw_in/2
    _hy = (_FS*1.30/72)/_ph_in/2
    _best, _bd = _search(_ch, _hx, _hy)
    if _ch == 'B' and _best is not None:
        # nudge to the right, away from the DS2 inset box
        _FXMIN['B'] = _best[0] + 0.040
        _b2, _d2 = _search(_ch, _hx, _hy)
        if _b2 is not None: _best, _bd = _b2, _d2
    assert _best is not None, _txt
    _placed.append((_best[0], _best[1], _hx, _hy))
    ax_ov.text(_best[0], _best[1], _txt, transform=ax_ov.transAxes, fontsize=_FS,
               fontweight='bold', color=CHAIN_RGB['PRO'+_ch], ha='center', va='center', zorder=7)
    print('  %s at (%.3f, %.3f), %.0f px from its own chain' % (_txt, _best[0], _best[1], _bd))

# ---- DNA sequence above the overview, aligned to the rendered duplex ----
pairs = G['dna']['pairs']
fx_raw = project('overview', np.array([p['mid'] for p in pairs]))[:, 0]
# the C1'-C1' midpoints wobble with the helical phase; place the letters on the
# least-squares line through them so the spacing is even and still registered
i_ = np.arange(len(pairs))
b_, a_ = np.polyfit(i_, fx_raw, 1)
fx = a_ + b_ * i_
print('letter spacing: raw %.5f-%.5f, fitted %.5f' %
      (np.diff(np.sort(fx_raw)).min(), np.diff(np.sort(fx_raw)).max(), abs(b_)))
yt, yb = 1.075, 1.028
for p_, x in zip(pairs, fx):
    ax_ov.text(x, yt, p_['top'], transform=ax_ov.transAxes, fontsize=5.0,
               family='DejaVu Sans Mono', ha='center', va='center', color=SEQ_COL)
    ax_ov.text(x, yb, p_['bottom'], transform=ax_ov.transAxes, fontsize=5.0,
               family='DejaVu Sans Mono', ha='center', va='center', color=SEQ_COL)
# pairs[0] is the 5' end of the top strand; it may project to either side
fwd = fx[0] < fx[-1]
tl, tr = ("5\u2032", "3\u2032") if fwd else ("3\u2032", "5\u2032")
bl, br = ("3\u2032", "5\u2032") if fwd else ("5\u2032", "3\u2032")
xl, xr = fx.min(), fx.max()
d = 0.034
HALF = 0.004          # half the length of the dash
for y in (yt, yb):
    for cx in (xl - d / 2.0, xr + d / 2.0):
        ax_ov.plot([cx - HALF, cx + HALF], [y, y], transform=ax_ov.transAxes,
                   color='0.45', lw=0.7, clip_on=False, zorder=3)
for x, y, t in ((xl-d, yt, tl), (xr+d, yt, tr), (xl-d, yb, bl), (xr+d, yb, br)):
    ax_ov.text(x, y, t, transform=ax_ov.transAxes, fontsize=5.2, color='0.35',
               ha='center', va='center')

# ---- 5' and 3' ends marked on the structure ----------------------------
for t in G['dna']['termini']:
    f = project('overview', np.array(t['world']))[0]
    off = np.array([-0.018 if f[0] < 0.5 else 0.018, 0.030 if f[1] > 0.5 else -0.030])
    ax_ov.plot([f[0], f[0]+off[0]], [f[1], f[1]+off[1]], transform=ax_ov.transAxes,
               color=DNA_GREY, lw=0.6, zorder=6)
    ax_ov.text(f[0]+off[0], f[1]+off[1], t['text'].replace("'", '\u2032'),
               transform=ax_ov.transAxes, fontsize=5.6, fontweight='bold', color=DNA_GREY,
               ha='center', va='center', zorder=7,
               bbox=dict(boxstyle='round,pad=0.10', fc='white', ec='none', alpha=0.75))

# ---- residue labels ------------------------------------------------------
def ink_mask(key):
    im = np.array(Image.open(f'{key}.png').convert('RGB')).astype(int)
    m = (255 - im).sum(2) > 45
    s = 8; h, w = m.shape
    return m[:h//s*s, :w//s*s].reshape(h//s, s, w//s, s).mean((1, 3))

def seg_cross(p1, p2, p3, p4):
    def o(a, b, c): return np.sign((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]))
    return o(p1,p2,p3) != o(p1,p2,p4) and o(p3,p4,p1) != o(p3,p4,p2)

def place(ax, key, labs):
    p = panels[key]
    anchors = project(key, np.array([l['world'] for l in labs]))
    bb = ax.get_position(); pw_in, ph_in = bb.width*W, bb.height*H
    fs = 6.0
    boxes = [((len(l['text'])*0.62*fs/72)/pw_in/2 + 0.012,
              (fs*1.25/72)/ph_in/2 + 0.010) for l in labs]
    M = ink_mask(key); gh, gw = M.shape
    def ink(c, half):
        x0 = int(max(0, (c[0]-half[0])*gw)); x1 = int(min(gw, np.ceil((c[0]+half[0])*gw)))
        y0 = int(max(0, (1-c[1]-half[1])*gh)); y1 = int(min(gh, np.ceil((1-c[1]+half[1])*gh)))
        if x1 <= x0 or y1 <= y0: return 1.0
        return float(M[y0:y1, x0:x1].mean())
    cands = []
    for i, a in enumerate(anchors):
        cl = []
        for r in (0.045, 0.07, 0.10, 0.14, 0.19, 0.25, 0.31, 0.38):
            for t in np.radians(np.arange(0, 360, 12)):
                c = a + np.array([r*np.cos(t), r*np.sin(t)*(pw_in/ph_in)])
                if not (boxes[i][0]+0.004 < c[0] < 1-boxes[i][0]-0.004
                        and boxes[i][1]+0.004 < c[1] < 1-boxes[i][1]-0.004): continue
                cl.append((c, 9.0*ink(c, boxes[i]) + 2.0*r))
        cl.sort(key=lambda z: z[1]); cands.append(cl)
    placed = {}
    for i in sorted(range(len(labs)), key=lambda i: len(cands[i])):
        best, bc = None, 1e9
        for c, base in cands[i][:160]:
            cost, ok = base, True
            for j, (cj, _) in placed.items():
                dx = abs(c[0]-cj[0]) - (boxes[i][0]+boxes[j][0])
                dy = abs(c[1]-cj[1]) - (boxes[i][1]+boxes[j][1])
                if dx < 0 and dy < 0: ok = False; break
                cost += 0.35*max(0.0, 0.05-max(dx, dy))
            if not ok: continue
            for j, (cj, _) in placed.items():
                if seg_cross(anchors[i], c, anchors[j], cj): cost += 0.8
            if cost < bc: bc, best = cost, c
        placed[i] = (best if best is not None else cands[i][0][0], bc)
    PIN = {}
    for (pk, pseg, ptxt), (rseg, rtxt) in PIN.items():
        if pk != key: continue
        ii = [n for n, l in enumerate(labs) if l['seg'] == pseg and l['text'] == ptxt]
        jj = [n for n, l in enumerate(labs) if l['seg'] == rseg and l['text'] == rtxt]
        if not (ii and jj): continue
        i0, j0 = ii[0], jj[0]
        cj = placed[j0][0]
        opts = []
        for sgn in (-1, 1):
            c = (cj[0] + sgn*(boxes[j0][0] + boxes[i0][0] + 0.012), cj[1])
            if not (boxes[i0][0] < c[0] < 1-boxes[i0][0]): continue
            opts.append((ink(c, boxes[i0]), c))
        if opts:
            placed[i0] = (min(opts)[1], 0.0)
            print(f'   pinned {pseg} {ptxt} beside {rseg} {rtxt} at ({placed[i0][0][0]:.3f}, {placed[i0][0][1]:.3f})')
    for i, l in enumerate(labs):
        a = anchors[i]; c = placed[i][0]; col = CHAIN_RGB[l['seg']]
        ax.plot([a[0], c[0]], [a[1], c[1]], transform=ax.transAxes, color=col, lw=0.6,
                zorder=4, solid_capstyle='round', alpha=0.95)
        ax.plot([a[0]], [a[1]], transform=ax.transAxes, marker='o', ms=1.9, color=col,
                zorder=5, mec='white', mew=0.35)
        ax.text(c[0], c[1], l['text'], transform=ax.transAxes, fontsize=fs, fontweight='bold',
                color=col, ha='center', va='center', zorder=6,
                bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.78))

for k in ROW1 + ROW2:
    place(axs[k], k, G['regions'][k]['labels'])

fig.canvas.draw()
rr = fig.canvas.get_renderer()
tx = [(t, t.get_window_extent(rr)) for t in fig.findobj(mpl.text.Text)
      if t.get_text().strip() and t.get_visible()]
print('out of bounds:', [t.get_text()[:28] for t, b in tx
                         if not (b.x0 >= -1 and b.y0 >= -1 and b.x1 <= fig.bbox.x1+1 and b.y1 <= fig.bbox.y1+1)])
fig.savefig('korb_ms_figZ_tetramer_structure.png', dpi=400)
fig.savefig('korb_ms_figZ_tetramer_structure.svg')
print('saved', Image.open('korb_ms_figZ_tetramer_structure.png').size)
