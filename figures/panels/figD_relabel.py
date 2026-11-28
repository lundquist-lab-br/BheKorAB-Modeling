import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# skill:figure-style kernel.py (auto-injected on skill load)
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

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
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


apply_figure_style(sizes=(12, 11, 10))

cp = pd.read_csv(_os.path.join(RESULTS, "korb_core_pair_distances.csv"))

REPL = ['cis rep1', 'cis rep2', 'cis rep3', 'straddle rep1', 'straddle rep2', 'straddle rep3']
XMAX = {r: float(cp[cp.replica == r].t_ns.max()) for r in REPL}
CIF = {'DS1 B-C': '#B4418E', 'DS2 A-B': '#1B9E77', 'DS2 C-D': '#0072B2'}
PAIRLAB = [('DS1 B-C', 'L6-L17'), ('DS1 B-C', 'M9-I13'), ('DS2 A-B', 'I32-I35'),
           ('DS2 A-B', 'L46-I43'), ('DS2 A-B', 'V47-V47')]
FS_OCC, FS_ROW, FS_REP, FS_GRP, FS_AX, FS_LEG = 8, 10, 10, 11, 11, 9

fig = plt.figure(figsize=(9.0, 6.4))
gs = fig.add_gridspec(5, 6, width_ratios=[XMAX[r] for r in REPL], wspace=0.13, hspace=0.30,
                      left=0.085, right=0.945, top=0.805, bottom=0.095)
axs = np.empty((5, 6), dtype=object)
for i, (iface, pair) in enumerate(PAIRLAB):
    ifaces = ['DS1 B-C'] if iface.startswith('DS1') else ['DS2 A-B', 'DS2 C-D']
    for j, r in enumerate(REPL):
        ax = fig.add_subplot(gs[i, j], sharey=axs[0, 0] if (i or j) else None)
        axs[i, j] = ax
        ax.set_xlim(0, XMAX[r])
        ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
        ax.axhline(4.5, color='0.35', lw=0.6, ls=(0, (2, 2)), zorder=2)
        for k in ifaces:
            d = cp[(cp.replica == r) & (cp.interface == k) & (cp.pair == pair)]
            for cpy, ls, z in (('rev', (0, (2, 1.2)), 4), ('fwd', '-', 3)):
                dd = d[d.sym_copy == cpy]
                if len(dd):
                    ax.plot(dd.t_ns, dd.min_dist_A, color=CIF[k], lw=0.6, ls=ls, zorder=z)
        ax.set_xticks([0, 50, 100, 150])
        if i < 4:
            ax.tick_params(labelbottom=False)
        if j > 0:
            ax.tick_params(labelleft=False)
        placings = [(1.0, 'right', ifaces[0])] if len(ifaces) == 1 else [(0.0, 'left', 'DS2 A-B'), (1.0, 'right', 'DS2 C-D')]
        for xo, ha, k in placings:
            dd = cp[(cp.replica == r) & (cp.interface == k) & (cp.pair == pair) & (cp.t_ns > 10)]
            if len(dd):
                ax.text(xo, 1.04, f'{(dd.min_dist_A < 4.5).mean():.2f}', transform=ax.transAxes,
                        ha=ha, va='bottom', fontsize=FS_OCC, color=CIF[k])
    lab = pair.replace('-', '–')
    axs[i, 5].text(1.22, 0.5, lab, transform=axs[i, 5].transAxes, rotation=270,
                   va='center', ha='center', fontsize=FS_ROW, color=CIF[iface])
axs[0, 0].set_ylim(2.6, 9.5)
axs[0, 0].set_yticks([3, 5, 7, 9])
fig.supxlabel('production time (ns)', fontsize=FS_AX, y=0.018)
fig.supylabel('minimum heavy-atom distance (Å)', fontsize=FS_AX, x=0.012)

ytop = axs[0, 0].get_position().y1
for j, r in enumerate(REPL):
    p = axs[0, j].get_position()
    fig.text((p.x0 + p.x1) / 2, ytop + 0.030, f"replica {r[-1]}", ha='center', va='bottom', fontsize=FS_REP)
_hmax = (FS_REP * 1.35 / 72) / 6.4
yrule = ytop + 0.030 + _hmax + 0.55 * _hmax
for (j0, j1, lab) in ((0, 2, 'same-face model'), (3, 5, 'alternating-face model')):
    x0 = axs[0, j0].get_position().x0
    x1 = axs[0, j1].get_position().x1
    fig.add_artist(Line2D([x0, x1], [yrule, yrule], color='0.4', lw=0.9))
    fig.text((x0 + x1) / 2, yrule + 0.012, lab, ha='center', va='bottom', fontsize=FS_GRP)
fig.legend(handles=[
    Line2D([], [], color=CIF['DS1 B-C'], lw=1.2, label='DS1, chains B–C'),
    Line2D([], [], color=CIF['DS2 A-B'], lw=1.2, label='DS2, chains A–B'),
    Line2D([], [], color=CIF['DS2 C-D'], lw=1.2, label='DS2, chains C–D'),
    Line2D([], [], color='0.3', lw=1.0, label='left residue on left chain, e.g. L46$^{A}$···I43$^{B}$'),
    Line2D([], [], color='0.3', lw=1.0, ls=(0, (2, 1.2)), label='swapped, e.g. I43$^{A}$···L46$^{B}$'),
    Line2D([], [], color='0.35', lw=0.6, ls=(0, (2, 2)), label='4.5 Å contact cut-off')],
    loc='lower left', bbox_to_anchor=(0.085, 0.945), ncol=3, fontsize=FS_LEG,
    handlelength=1.8, columnspacing=1.6, labelspacing=0.35)
fig.canvas.draw()
fig.savefig('FigE_conserved_core_pairs.png', dpi=300)
fig.savefig('FigE_conserved_core_pairs.svg')