# -*- coding: utf-8 -*-
"""Assemble the protomer comparison figure."""
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.image import imread
from PIL import Image

M = json.load(open('map_p.json'))
import os
OVR = json.load(open('label_overrides.json')) if os.path.exists('label_overrides.json') else {}
SEQ_K = "MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT"
COL = {'DS1': '#1F77B4', 'DS2': '#D4901A', 'DBD': '#12836A', 'link': '#8C8C93'}
REGIONS = {'korb': [('DS1 (1\u201321)', 1, 21, COL['DS1']), ('DS2 (25\u201348)', 25, 48, COL['DS2']),
                    ('linker', 49, 60, COL['link']), ('DNA-binding domain (61\u201389)', 61, 89, COL['DBD'])],
           'hns':  [('DS1 (1\u201340)', 1, 40, COL['DS1']), ('DS2 (57\u201383)', 57, 83, COL['DS2']),
                    ('linker', 84, 90, COL['link']), ('DNA-binding domain (91\u2013137)', 91, 137, COL['DBD'])]}
STICKS = {'korb': [(66,'R'),(67,'G'),(68,'R')],
          'hns': [(112,'Q'),(113,'G'),(114,'R')]}
STICK_COL = {'korb': {r: (COL['DS1'] if r <= 21 else COL['DS2'] if r <= 48 else COL['DBD']) for r,_ in STICKS['korb']},
             'hns': {r: COL['DBD'] for r,_ in STICKS['hns']}}

def crop(tag, pad_A=5.0):
    im = np.array(Image.open(f'{tag}_m.png').convert('RGB'))
    ink = (255 - im.astype(int)).sum(2) > 30
    ys, xs = np.nonzero(ink)
    ppa = abs(M[tag]['ex'][0]); pad = int(pad_A*ppa)
    x0 = max(0, xs.min()-pad); x1 = min(im.shape[1], xs.max()+pad+1)
    y0 = max(0, ys.min()-pad); y1 = min(im.shape[0], ys.max()+pad+1)
    Image.fromarray(im[y0:y1, x0:x1]).save(f'{tag}_crop.png')
    return (x0, y0, x1-x0, y1-y0, ppa)

def atom(tag, resid, name):
    return np.array(M[tag]['coords'][f'{resid}|{name}'])

def sc_tip(tag, resid):
    """furthest side-chain heavy atom from CA"""
    ca = atom(tag, resid, 'CA')
    best, bd = ca, -1
    for k, v in M[tag]['coords'].items():
        r, n = k.split('|')
        if int(r) != resid or n in ('N','C','O','CA') or n.startswith('H'): continue
        d = np.linalg.norm(np.array(v)-ca)
        if d > bd: bd, best = d, np.array(v)
    return best

def ca_centroid(tag, a, b):
    P = [np.array(v) for k, v in M[tag]['coords'].items()
         if k.endswith('|CA') and a <= int(k.split('|')[0]) <= b]
    return np.mean(P, 0)

GEO = {t: crop(t) for t in ('korb','hns')}
def to_ax(tag, p):
    """view-frame point -> axes fraction of the cropped panel"""
    x0, y0, w, h, ppa = GEO[tag]
    o = np.array(M[tag]['origin'])
    px = o[0] + p[0]*ppa - x0
    py = o[1] - p[1]*ppa - y0
    return np.array([px/w, 1 - py/h])

mpl.rcParams.update({'font.family':'sans-serif','font.size':8,'pdf.fonttype':42,
                     'svg.fonttype':'none',
                     'font.sans-serif':['Helvetica','Arial','DejaVu Sans']})
Wfig = 7.2
wk, hk = GEO['korb'][2]/GEO['korb'][4], GEO['korb'][3]/GEO['korb'][4]   # angstrom
wh, hh = GEO['hns'][2]/GEO['hns'][4], GEO['hns'][3]/GEO['hns'][4]
L, Rr, TOP, BOT, GAP = 0.015, 0.995, 0.955, 0.020, 0.030
scale = (Rr - L - GAP)/(wk + wh)          # figure fraction per angstrom
pk, ph = wk*scale, wh*scale
# vertical registration: the long oligomerization helix of KorB (alpha1) is put at the
# same height as the corresponding helix of H-NS (alpha3) instead of top-aligning the panels
HELIX = {'korb': (3, 39), 'hns': (23, 68)}
VIEW = {}
for t in ('korb', 'hns'):
    x0c, y0c, wc, hc, ppa = GEO[t]
    ytop = (M[t]['origin'][1] - y0c)/ppa
    VIEW[t] = (ytop, ytop - hc/ppa)
SHIFT = {'hns': 0.0,
         'korb': float(ca_centroid('hns', *HELIX['hns'])[1] - ca_centroid('korb', *HELIX['korb'])[1])}
vtop = max(VIEW[t][0] + SHIFT[t] for t in ('korb', 'hns'))
vbot = min(VIEW[t][1] + SHIFT[t] for t in ('korb', 'hns'))
Hfig = Wfig*scale*(vtop - vbot)/(TOP - BOT)
fig = plt.figure(figsize=(Wfig, Hfig))
aspect = Wfig/Hfig
hk_f, hh_f = hk*scale*aspect, hh*scale*aspect
axes = {}
for tag, x, w, h in (('korb', L, pk, hk_f), ('hns', L + pk + GAP, ph, hh_f)):
    ytop_f = TOP - (vtop - (VIEW[tag][0] + SHIFT[tag]))*scale*aspect
    ax = fig.add_axes([x, ytop_f - h, w, h]); axes[tag] = ax
    ax.imshow(imread(f'{tag}_crop.png')); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
print('figure %.2f x %.2f in; panels %.3f and %.3f wide' % (Wfig, Hfig, pk, ph))

def ink_mask(tag, s=8):
    im = np.array(Image.open(f'{tag}_crop.png').convert('RGB')).astype(int)
    m = (255-im).sum(2) > 45
    h, w = m.shape
    return m[:h//s*s, :w//s*s].reshape(h//s, s, w//s, s).mean((1,3))

def seg_cross(p1,p2,p3,p4):
    def o(a,b,c): return np.sign((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
    return o(p1,p2,p3)!=o(p1,p2,p4) and o(p3,p4,p1)!=o(p3,p4,p2)


def seg_box(p0, p1, c, half):
    """does segment p0-p1 intersect the axis-aligned box centred at c?"""
    lo = (c[0]-half[0], c[1]-half[1]); hi = (c[0]+half[0], c[1]+half[1])
    t0, t1 = 0.0, 1.0
    for k in (0, 1):
        d = p1[k]-p0[k]
        if abs(d) < 1e-12:
            if p0[k] < lo[k] or p0[k] > hi[k]: return False
            continue
        a = (lo[k]-p0[k])/d; b = (hi[k]-p0[k])/d
        if a > b: a, b = b, a
        t0 = max(t0, a); t1 = min(t1, b)
        if t0 > t1: return False
    return True

def clip_to_box(a, c, half):
    """point where the segment a->c first meets the label box around c"""
    d = (c[0]-a[0], c[1]-a[1])
    best = 1.0
    for k in (0, 1):
        if abs(d[k]) < 1e-12: continue
        for edge in (c[k]-half[k], c[k]+half[k]):
            t = (edge-a[k])/d[k]
            if 0 <= t <= 1:
                o = 1-k
                q = a[o] + t*d[o]
                if abs(q-c[o]) <= half[o] + 1e-9: best = min(best, t)
    return (a[0]+best*d[0], a[1]+best*d[1])

LEADER_IN = 0.45

def place(tag, labs, fs=6.4, radii=(0.03,0.05,0.08,0.12,0.17,0.23)):
    FS = [l.get('fs', fs) for l in labs]
    RAD = [l.get('radii', radii) for l in labs]
    ax = axes[tag]; bb = ax.get_position()
    pw_in, ph_in = bb.width*Wfig, bb.height*Hfig
    anchors = [to_ax(tag, l['p']) for l in labs]
    boxes = [((len(l['text'])*0.60*FS[i]/72)/pw_in/2 + 0.008,
              (FS[i]*1.25/72)/ph_in/2 + 0.006) for i, l in enumerate(labs)]
    Mk = ink_mask(tag); gh, gw = Mk.shape
    _gy, _gx = np.nonzero(Mk > 0.02)
    INKC = np.array([(_gx.mean()+0.5)/gw, 1-(_gy.mean()+0.5)/gh])   # centre of the molecule
    def ink(c, half):
        x0=int(max(0,(c[0]-half[0])*gw)); x1=int(min(gw,np.ceil((c[0]+half[0])*gw)))
        y0=int(max(0,(1-c[1]-half[1])*gh)); y1=int(min(gh,np.ceil((1-c[1]+half[1])*gh)))
        if x1<=x0 or y1<=y0: return 1.0
        return float(Mk[y0:y1, x0:x1].mean())
    cands=[]
    for i,a in enumerate(anchors):
        cl=[]; cl_clean=[]; l = labs[i]
        for r in RAD[i]:
            for t in np.radians(np.arange(0,360,12)):
                c = a + np.array([r*np.cos(t), r*np.sin(t)*(pw_in/ph_in)])
                if not (boxes[i][0]+0.003 < c[0] < 1-boxes[i][0]-0.003
                        and boxes[i][1]+0.003 < c[1] < 1-boxes[i][1]-0.003): continue
                if l.get('outward'):
                    d = a - INKC; n = np.linalg.norm(d)
                    o = c - a; m = np.linalg.norm(o)
                    if n > 1e-6 and m > 1e-6 and float(d @ o)/(n*m) < 0.40: continue
                v = ink(c, boxes[i])
                cl.append((c, l.get('wink', 14.0)*v + l.get('wr', 2.2)*r))
                if 'maxink' in l and v <= l['maxink']: cl_clean.append((c, l.get('wr', 2.2)*r))
        if cl_clean: cl = cl_clean
        cl.sort(key=lambda z: z[1]); cands.append(cl)
    placed={}
    for i in sorted(range(len(labs)), key=lambda i: (labs[i].get('prio', 1), len(cands[i]))):
        if 'sync_y' in labs[i]:
            j=[k for k,x in enumerate(labs) if x['text']==labs[i]['sync_y']]
            if j and j[0] in placed:
                placed[i]=np.array([anchors[i][0]+labs[i].get('dx',0.0), placed[j[0]][1]])
                continue
        best,bc=None,1e9
        for c,base in cands[i][:200]:
            cost,ok=base,True
            for j,cj in placed.items():
                dx=abs(c[0]-cj[0])-(boxes[i][0]+boxes[j][0])
                dy=abs(c[1]-cj[1])-(boxes[i][1]+boxes[j][1])
                if dx<0 and dy<0: ok=False; break
                cost += 0.4*max(0.0, 0.04-max(dx,dy))
            if not ok: continue
            for j,cj in placed.items():
                if seg_cross(anchors[i],c,anchors[j],cj): cost += 0.9
            if labs[i].get('leader', True):
                end = clip_to_box(anchors[i], c, boxes[i])
                for j,cj in placed.items():
                    if seg_box(anchors[i], end, cj, boxes[j]): cost += 2.5
            for j,cj in placed.items():
                if labs[j].get('leader', True):
                    ej = clip_to_box(anchors[j], cj, boxes[j])
                    if seg_box(anchors[j], ej, c, boxes[i]): cost += 2.5
            if cost<bc: bc,best=cost,c
        placed[i]= best if best is not None else cands[i][0][0]
    _ov = OVR.get(tag, {})
    for i,l in enumerate(labs):
        if l['text'] in _ov:
            fx, fy = _ov[l['text']]
            placed[i] = np.array([(fx-bb.x0)/bb.width, (fy-bb.y0)/bb.height])
    for i,l in enumerate(labs):
        a=anchors[i]; c=placed[i]
        _d_in = np.hypot((c[0]-a[0])*pw_in, (c[1]-a[1])*ph_in)
        if l['text'] in _ov:
            l=dict(l); l['leader']=False          # hand-placed: no leader
        elif l.get('leader_if_far') and _d_in > LEADER_IN:
            l=dict(l); l['leader']=True
        if l.get('leader', True):
            e = clip_to_box(a, c, boxes[i])
            ax.plot([a[0],e[0]],[a[1],e[1]],transform=ax.transAxes,color=l['c'],lw=0.55,
                    zorder=4,solid_capstyle='round',alpha=0.95)
            ax.plot([a[0]],[a[1]],transform=ax.transAxes,marker='o',ms=1.7,color=l['c'],
                    zorder=5,mec='white',mew=0.3)
        ax.text(c[0],c[1],l['text'],transform=ax.transAxes,fontsize=FS[i],color=l['c'],
                ha='center',va='center',zorder=6,fontweight=l.get('w','normal'))
    oob=[labs[i]['text'] for i in range(len(labs))
         if not (0<=placed[i][0]<=1 and 0<=placed[i][1]<=1)]
    print(tag,'labels out of bounds:',oob)

for tag in ('korb','hns'):
    labs=[]
    for r,one in STICKS[tag]:
        labs.append({'p': sc_tip(tag,r), 'text': f'{one}{r}', 'c': STICK_COL[tag][r],
                     'wr': 1.0, 'maxink': 0.02,
                     'radii': (0.045,0.06,0.075,0.09,0.11,0.13,0.16,0.20,0.25)})
    for e in M[tag]['ss']:
        labs.append({'p': ca_centroid(tag,e['first'],e['last']), 'text': e['name'], 'c':'0.30',
                     'fs': 7.4, 'w': 'bold', 'leader': False, 'wr': 1.0, 'maxink': 0.015, 'prio': 2,
                     'outward': True, 'leader_if_far': True,
                     'radii': (0.03,0.04,0.05,0.065,0.08,0.10,0.12,0.15,0.19)})
    resids = sorted({int(k.split('|')[0]) for k in M[tag]['coords'] if k.endswith('|CA')})
    for r, txt in ((resids[0], 'N-term'), (resids[-1], 'C-term')):
        labs.append({'p': atom(tag, r, 'CA'), 'text': txt, 'c': '0.25', 'fs': 6.8, 'w': 'bold',
                     'radii': (0.045,0.07,0.10,0.14), 'leader': False})
    for t,a,b,c in REGIONS[tag]:
        d={'p': ca_centroid(tag,a,b), 'text': t, 'c': c, 'w':'bold',
           'fs': 7.4, 'radii': (0.07,0.11,0.15,0.20,0.26,0.33),
           'wink': 30.0, 'wr': 1.2, 'leader': False, 'prio': 0}
        if tag=='korb' and t.startswith('DS2'): d.update(sync_y='DS1 (1\u201321)', dx=0.03, prio=0.5)
        labs.append(d)
    place(tag, labs)

for tag,lab in (('korb','A'),('hns','B')):
    bb=axes[tag].get_position()
    fig.text(bb.x0+0.004, TOP + 0.038, lab, fontsize=11, fontweight='bold', va='top', ha='left')
fig.savefig('korb_ms_figH_protomer.png', dpi=400)
fig.savefig('korb_ms_figH_protomer.svg', dpi=400)
print('saved', Image.open('korb_ms_figH_protomer.png').size)
