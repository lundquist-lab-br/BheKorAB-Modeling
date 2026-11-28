import sys, os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import LinearSegmentedColormap

def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif", "font.size": base, "axes.labelsize": base,
        "axes.titlesize": base, "legend.fontsize": secondary, "xtick.labelsize": tick,
        "ytick.labelsize": tick, "axes.linewidth": 0.6, "xtick.direction": "out",
        "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": boxed,
        "axes.spines.right": boxed, "axes.spines.left": frame != "none",
        "axes.spines.bottom": frame != "none", "axes.grid": bool(grid),
        "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 300,
        "savefig.bbox": "tight", "axes.titleweight": "normal",
        "axes.titlelocation": "left", "axes.labelweight": "normal",
        "lines.linewidth": 1.2, "patch.linewidth": 0.6, "pdf.fonttype": 42,
        "ps.fonttype": 42
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)

apply_figure_style()
import matplotlib as _mpl; _mpl.rcParams['svg.fonttype']='none'

CSYS = {'cis': '#5B3A8C', 'straddle': '#1B9E77'}
SYSNAME = {'cis': 'same-face', 'straddle': 'alternating-face'}
LS = {1: '-', 2: (0,(3,1.5)), 3: (0,(1,1.2))}
cmap = LinearSegmentedColormap.from_list('occ', ['#FFFFFF','#C6DBEF','#6BAED6','#2171B5','#08306B'])
seq = "MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT"
IF = ['DS2 A-B','DS1 B-C','DS2 C-D']
SYSLAB = {'cis':'same-face model','straddle':'alternating-face model'}

P = dict(np.load('pooled21.npz'))
ret = pd.read_csv('korb_interface_retention.csv')
cnt = pd.read_csv('korb_interface_contact_counts.csv')
cnt['replica'] = cnt.arch.map({'same-face':'cis','alternating-face':'straddle'}) + ' rep' + cnt.rep.astype(str)
print('pairs per frame:', cnt.groupby(['iface'])['npairs'].mean().round(1).to_dict())
REPL = [f'{s} rep{r}' for s in ('cis','straddle') for r in (1,2,3)]
TMAX = float(np.ceil(ret.t_ns.max()/10)*10)

W, H, mw, gap = 8.0, 10.0, 2.3, 0.14/8.0
x0 = 0.62/W; xr = (0.62 + 2*mw + 0.14 + 0.80)/W; rw = 1.62/W
row_h = mw/H; ytops = [1 - 0.78/H - i*(mw+0.83)/H for i in range(3)]
fig = plt.figure(figsize=(W,H)); allax = {}
for i, k in enumerate(IF):
    lo, hi = (24,50) if k.startswith('DS2') else (1,25)
    res = list(range(lo,hi+1)); lab = [f'{seq[r-1]}{r}' for r in res]
    for j, s in enumerate(CSYS):
        ax = fig.add_axes([x0 + j*(mw/W+gap), ytops[i]-row_h, mw/W, row_h]); allax[(i,j)] = ax
        M_ = P[f'{s}|{k}'][lo-1:hi, lo-1:hi]; R = P[f'ref|{s}|{k}'][lo-1:hi, lo-1:hi]
        for r_ in res[1:]:
            ax.axvline(r_-0.5, color='0.92', lw=0.35, zorder=0); ax.axhline(r_-0.5, color='0.92', lw=0.35, zorder=0)
        im = ax.imshow(np.ma.masked_less(M_.T, 0.05), origin='lower',
                       cmap=cmap, vmin=0, vmax=1,
                       extent=(lo-0.5, hi+0.5, lo-0.5, hi+0.5), zorder=2, interpolation='nearest')
        for a_, b_ in zip(*np.where(R)):
            ax.add_patch(Rectangle((lo+a_-0.5, lo+b_-0.5), 1, 1, fill=False, ec='#D55E00', lw=0.7, zorder=3))
        ax.set_xticks(res); ax.set_xticklabels(lab, rotation=90, fontsize=5.5); ax.set_yticks(res)
        ax.set_yticklabels(lab if j==0 else [], fontsize=5.5); ax.tick_params(length=1.5, pad=1.5, width=0.4)
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.6)
        ax.set_xlabel(f'residue of protomer {k[-3]}', labelpad=2, fontsize=7)
        if j == 0: ax.set_ylabel(f'residue of protomer {k[-1]}', labelpad=2, fontsize=7)
        ax.set_title(f'{k[:3]} interface ({k[-3]}–{k[-1]}), {SYSLAB[s]}', loc='left', fontsize=7, pad=4, color=CSYS[s])
    ax = fig.add_axes([xr, ytops[i]-row_h, rw, row_h]); allax[(i,2)] = ax
    ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
    for r_ in REPL:
        d = cnt[(cnt.replica==r_)&(cnt.iface==k)].sort_values('t'); s = r_.split()[0]
        ax.plot(d.t, d.npairs.rolling(5, center=True, min_periods=1).mean(),
                color=CSYS[s], lw=0.95, ls=LS[int(r_[-1])], zorder=3)
    ax.set_xlim(0, TMAX); ax.set_ylim(18, 62); ax.set_yticks([20,30,40,50,60]); ax.set_xticks([0,50,100,150])
    ax.set_xlabel('production time (ns)', fontsize=7, labelpad=2)
    ax.set_ylabel('residue pairs in contact (within 4.5 Å)', fontsize=7, labelpad=2)
    ax.set_title(f'{k[:3]} ({k[-3]}–{k[-1]}) interface size', loc='left', fontsize=7, pad=4)
    p = allax[(i,0)].get_position(); fig.text(p.x0-0.052, p.y1+0.012, 'ABC'[i], fontsize=13, fontweight='bold', va='bottom', ha='left')
h = [Line2D([],[],color=CSYS[s],lw=0.95,ls=LS[r_],label=f'{SYSNAME[s]} replica {r_}') for s in ('cis','straddle') for r_ in (1,2,3)]
allax[(1,2)].legend(handles=h, loc='lower left', fontsize=5.5, handlelength=2.4, borderaxespad=0.3, ncol=2, columnspacing=1.0, labelspacing=0.3)
cax = fig.add_axes([x0, 1-0.22/H, 2.0/W, 0.09/H]); cb = fig.colorbar(im, cax=cax, orientation='horizontal')
cb.ax.tick_params(labelsize=6, length=2); cb.outline.set_linewidth(0.5)
fig.text(x0+2.1/W, 1-0.175/H, 'fraction of frames in contact after 10 ns', fontsize=7, va='center')
fig.legend(handles=[Patch(fc='none', ec='#D55E00', lw=0.9, label='pair in contact at the start of production')],
           loc='upper left', bbox_to_anchor=(0.60, 1-0.02/H), fontsize=7, handlelength=1.0, handleheight=1.0)
fig.canvas.draw()
fig.savefig('FigC_oligomerization_interfaces.png', dpi=300)
fig.savefig('FigC_oligomerization_interfaces.svg')