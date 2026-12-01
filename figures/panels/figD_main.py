"""Composer of the two-panel main-text version of Figure D.

Panel A is the AT-hook engagement time course, panel B the top-down view of the
duplex; the two are pasted into one canvas in Pillow with the panel letters
drawn on, which is why this figure has no SVG. Writes
FigD_main_dna_engagement.png and figD_main_occupancy.csv.

`figX_relabel.py` writes the fuller FigD_dna_engagement.png; both are in
`figures/final/`. Recovered from the session that produced the figure, so it
expects figD_panelB.png next to it.
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw, ImageFont
import matplotlib.font_manager as fm

mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 7,
    'axes.linewidth': 0.6,
    'axes.labelsize': 7,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'xtick.major.size': 2.5,
    'ytick.major.size': 2.5,
    'legend.fontsize': 7,
    'legend.frameon': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})
mpl.rcParams['svg.fonttype'] = 'none'

rgr = pd.read_csv('korb_rgr_timeseries.csv')
fpd = pd.read_csv('korb_arg68_footprint.csv')

CHAIN = {'A': '#1F77B4', 'B': '#D4901A', 'C': '#12836A', 'D': '#D7789E'}
CSYS  = {'cis': '#5B3A8C', 'straddle': '#1B9E77'}
cmap  = LinearSegmentedColormap.from_list('occ', ['#FFFFFF', '#C6DBEF', '#6BAED6', '#2171B5', '#08306B'])

KEEP = {'cis': 'cis rep2', 'straddle': 'straddle rep2'}
NEWNAME = 'replica 1'
XMAX = 160.0

# ---------------- panel A ----------------
fig = plt.figure(figsize=(7.4, 3.6))
gs = fig.add_gridspec(2, 2, wspace=0.09, hspace=0.30,
                      left=0.075, right=0.945, top=0.760, bottom=0.115)
axs = np.empty((2, 2), dtype=object)
RES = ['arg66_A', 'arg68_A']
RESLAB = ['Arg66', 'Arg68']

occ_rows = []
for i, col in enumerate(RES):
    for j, s in enumerate(('cis', 'straddle')):
        ax = fig.add_subplot(gs[i, j], sharey=axs[0, 0] if (i or j) else None)
        axs[i, j] = ax
        ax.set_xlim(0, XMAX)
        ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
        ax.axhline(3.5, color='0.35', lw=0.6, ls=(0, (2, 2)), zorder=1)
        ax.set_xticks([0, 50, 100, 150])
        if i == 0:
            ax.tick_params(labelbottom=False)
        if j > 0:
            ax.tick_params(labelleft=False)
        for p in 'ABCD':
            d = rgr[(rgr.replica == KEEP[s]) & (rgr.protomer == p)]
            ax.plot(d.t_ns, d[col], color=CHAIN[p], lw=0.6, zorder=2 + 'ABCD'.index(p))
        for k, p in enumerate('ABCD'):
            ww = rgr[(rgr.replica == KEEP[s]) & (rgr.protomer == p) & (rgr.t_ns > 10)]
            o = float((ww[col] < 3.5).mean())
            occ_rows.append((s, NEWNAME, RESLAB[i], p, round(o, 3), int(len(ww))))
            ax.text(0.015 + k * 0.085, 1.03, f'{o:.2f}', color=CHAIN[p], transform=ax.transAxes,
                    ha='left', va='bottom', fontsize=5.5)
    axs[i, 1].text(1.035, 0.5, RESLAB[i], transform=axs[i, 1].transAxes, rotation=270,
                   va='center', ha='center', fontsize=8)

axs[0, 0].set_ylim(2, 15.2)
axs[0, 0].set_yticks([4, 8, 12])
fig.supxlabel('production time (ns)', fontsize=8, y=0.012)
fig.supylabel('minimum distance to a minor-groove acceptor (Å)', fontsize=8, x=0.012)

fig.canvas.draw()
ytop = axs[0, 0].get_position().y1
for j, (s, lab) in enumerate((('cis', 'same-face model'), ('straddle', 'alternating-face model'))):
    p = axs[0, j].get_position()
    fig.text((p.x0 + p.x1) / 2, ytop + 0.042, NEWNAME, ha='center', va='bottom', fontsize=7)
    y = ytop + 0.085
    fig.text((p.x0 + p.x1) / 2, y + 0.008, lab, ha='center', va='bottom', fontsize=8, color=CSYS[s])
    fig.add_artist(Line2D([p.x0, p.x1], [y, y], color='0.4', lw=0.8))

fig.legend(handles=[Line2D([], [], color=CHAIN[p], lw=1.2, label=f'protomer {p}') for p in 'ABCD'] +
                   [Line2D([], [], color='0.35', lw=0.6, ls=(0, (2, 2)), label='3.5 Å contact threshold'),
                    Patch(fc='0.92', ec='none', label='first 10 ns (not counted)')],
           loc='upper left', bbox_to_anchor=(0.065, 1.012), ncol=6, fontsize=7,
           handlelength=1.6, columnspacing=1.1)
fig.savefig('figD_panelA.png', dpi=300)
plt.close(fig)

# ---------------- panel B (unchanged, all three replicas) ----------------
REPL = [f'{s} rep{r}' for s in ('cis', 'straddle') for r in (1, 2, 3)]
NF2 = {r: int(((rgr[rgr.replica == r].t_ns > 10).sum()) / 4) for r in REPL}
occ_mat = lambda rep: fpd[fpd.replica == rep].pivot(index='protomer', columns='bp',
                                                    values='arg68_occupancy_4.5A').loc[list('ABCD')].values
M = {}
for s in ('cis', 'straddle'):
    reps = [f'{s} rep{r}' for r in (1, 2, 3)]
    M[s] = sum(NF2[r] * occ_mat(r) for r in reps) / sum(NF2[r] for r in reps)

seqA = "ATTAAAATTATAATAATGATATTAAAATTATAATAATGAT"
figf = plt.figure(figsize=(7.4, 1.75))
for j, (s, title) in enumerate((('cis', 'same-face model, replicas 1-3'),
                                ('straddle', 'alternating-face model, replicas 1-3'))):
    ax = figf.add_axes([0.075 + j * 0.44, 0.30, 0.385, 0.42])
    im = ax.imshow(np.ma.masked_less(M[s], 0.05), aspect='auto', cmap=cmap, vmin=0, vmax=1,
                   extent=(0.5, 40.5, 3.5, -0.5), interpolation='nearest', zorder=2)
    for b_ in range(1, 40):
        ax.axvline(b_ + 0.5, color='0.93', lw=0.3, zorder=1)
    for r_ in range(3):
        ax.axhline(r_ + 0.5, color='0.85', lw=0.4, zorder=1)
    for a_, b_ in ((0.5, 2.5), (38.5, 40.5)):
        ax.axvspan(a_, b_, color='0.88', lw=0, zorder=0)
    ax.set_yticks(range(4)); ax.set_yticklabels(list('ABCD') if j == 0 else [], fontsize=6)
    ax.set_xticks(range(1, 41)); ax.set_xticklabels(list(seqA), fontsize=5, family='DejaVu Sans Mono')
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.6)
    top = ax.secondary_xaxis('top')
    top.set_xticks([1, 10, 20, 30, 40]); top.tick_params(labelsize=6, length=2, pad=1)
    for sp in top.spines.values():
        sp.set_linewidth(0.6)
    ax.set_title(title, fontsize=7, loc='left', pad=11, color=CSYS[s])
    if j == 0:
        ax.set_ylabel('protomer', fontsize=7, labelpad=2)
    ax.set_xlabel('base pair (sequence of strand A, 5′ to 3′)', fontsize=7, labelpad=2)
cax = figf.add_axes([0.912, 0.30, 0.010, 0.42])
cb = figf.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=6, length=2)
cb.outline.set_linewidth(0.5); cb.set_ticks([0, 0.5, 1])
figf.text(0.975, 0.51, 'fraction of frames\nArg68 within 4.5 Å', rotation=90, fontsize=6, va='center', ha='center')
figf.savefig('figD_panelB.png', dpi=300)
plt.close(figf)

# ---------------- compose ----------------
bold = ImageFont.truetype(fm.findfont(fm.FontProperties(family='DejaVu Sans', weight='bold')), 42)
a_im = Image.open('figD_panelA.png').convert('RGB')
b_im = Image.open('figD_panelB.png').convert('RGB')
pad = 30
canvas = Image.new('RGB', (max(a_im.width, b_im.width), a_im.height + b_im.height + pad), 'white')
canvas.paste(a_im, (0, 0))
canvas.paste(b_im, (0, a_im.height + pad))
d = ImageDraw.Draw(canvas)
d.text((14, 6), 'A', font=bold, fill='black')
d.text((14, a_im.height + pad + 2), 'B', font=bold, fill='black')
canvas.save('FigD_main_dna_engagement.png', dpi=(300, 300))
pd.DataFrame(occ_rows, columns=['model', 'replica', 'residue', 'protomer', 'occ_3.5A', 'n_frames']
             ).to_csv('figD_main_occupancy.csv', index=False)
print('saved', canvas.size)
