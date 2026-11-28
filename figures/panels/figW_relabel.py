import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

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
        "savefig.bbox": "tight", "axes.titleweight": "normal", "axes.titlelocation": "left",
        "axes.labelweight": "normal", "lines.linewidth": 1.2, "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)

apply_figure_style()
import matplotlib as _mpl; _mpl.rcParams['svg.fonttype']='none'

CSYS = {'cis': '#5B3A8C', 'straddle': '#1B9E77'}
REPL = [f'{s} rep{r}' for s in ('cis', 'straddle') for r in (1, 2, 3)]

bend = pd.read_csv('korb_buckle_timeseries.csv')
Z = dict(np.load('hbond21.npz'))
RES = list(Z['res']); sel = [RES.index(r) for r in range(18, 23)]

XMAX = {r: float(np.ceil(bend[bend.replica == r].t_ns.max() / 10) * 10) for r in REPL}

def replica_grid(figsize=(7.4, 5.2), ylab=''):
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(4, 6, width_ratios=[XMAX[r] for r in REPL], wspace=0.10, hspace=0.26,
                          left=0.075, right=0.945, top=0.825, bottom=0.09)
    axs = np.empty((4, 6), dtype=object)
    for i in range(4):
        for j in range(6):
            axs[i, j] = fig.add_subplot(gs[i, j], sharey=axs[0, 0] if (i or j) else None)
            ax = axs[i, j]; ax.set_xlim(0, XMAX[REPL[j]])
            ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
            ax.set_xticks([t for t in (0, 50, 100, 150) if t <= XMAX[REPL[j]]])
            if i < 3: ax.tick_params(labelbottom=False)
            if j > 0: ax.tick_params(labelleft=False)
        axs[i, 5].text(1.22, 0.5, f'protomer {"ABCD"[i]}', transform=axs[i, 5].transAxes,
                       rotation=270, va='center', ha='center', fontsize=7)
    ytop = axs[0, 0].get_position().y1
    for j, r in enumerate(REPL):
        p = axs[0, j].get_position()
        fig.text((p.x0 + p.x1) / 2, ytop + 0.030, f'replica {r[-1]}', ha='center', va='bottom', fontsize=7)
    for (j0, j1, lab) in ((0, 2, 'same-face model, DNA-binding domains on one face'), (3, 5, 'alternating-face model, domains on alternating faces')):
        x0 = axs[0, j0].get_position().x0; x1 = axs[0, j1].get_position().x1; y = ytop + 0.066
        fig.text((x0 + x1) / 2, y + 0.006, lab, ha='center', va='bottom', fontsize=8)
        fig.add_artist(Line2D([x0, x1], [y, y], color='0.4', lw=0.8))
    fig.supxlabel('production time (ns)', fontsize=8, y=0.012)
    fig.supylabel(ylab, fontsize=8, x=0.012)
    return fig, axs

CALARM, CBEND = '#CC3311', '#333333'
fig3, axs = replica_grid(ylab='helix bend about Gln21/Ala22 (degrees)')
brk_rows = []
for j, r in enumerate(REPL):
    h = Z[f'h|{r}']; tg = Z[f't|{r}']
    for i, p in enumerate('ABCD'):
        d = bend[(bend.replica == r) & (bend.protomer == p)]; ax = axs[i, j]
        broken = (h[:, i, sel] > 5.0).any(1)
        ax.fill_between(tg, 0, 100, where=broken, step='mid', color=CALARM, alpha=0.18, lw=0, zorder=1)
        ax.plot(d.t_ns, d.bend_deg, color=CBEND, lw=0.6, zorder=3)
        m = tg > 10
        brk_rows.append((r, p, round(float(broken[m].mean()), 3), round(float(d[d.t_ns > 10].bend_deg.mean()), 1),
                         round(float(d[d.t_ns > 10].bend_deg.std()), 1), round(float(d[d.t_ns > 10].bend_deg.max()), 1)))
axs[0, 0].set_ylim(0, 95); axs[0, 0].set_yticks([0, 30, 60, 90])
fig3.legend(handles=[Line2D([], [], color=CBEND, lw=1.2, label='bend angle'),
                     Patch(fc=CALARM, alpha=0.18, ec='none', label='backbone H-bond broken (O of residues 18–22 to N of i+4, > 5 Å)'),
                     Patch(fc='0.92', ec='none', label='first 10 ns')],
            loc='upper left', bbox_to_anchor=(0.065, 1.0), ncol=3, fontsize=7, handlelength=1.6, columnspacing=1.3)
fig3.canvas.draw()
fig3.savefig('FigF_tetramer_helix_bending.png', dpi=300)
fig3.savefig('FigF_tetramer_helix_bending.svg')