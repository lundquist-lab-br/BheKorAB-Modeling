import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import sys, os
sys.path.insert(0, 'ana')
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from style import apply_figure_style
from times import ds1_times
apply_figure_style()
import matplotlib as _mpl; _mpl.rcParams['svg.fonttype']='none'

HOST = KORAB_DATA + "/BheKorB_DS1_dimer_noDNA/strided_23nov"
TMAX = 140.0
RUNS = ['v4 KCl rep1', 'v4 KCl rep2', 'v4 KCl rep3',
        'v4 KCl+Mg rep1', 'v4 KCl+Mg rep2', 'v4 KCl+Mg rep3']
TAG = {'ds1_v3_kcl50_r1_prod': 'v3 KCl rep1', 'ds1_v4_kcl50_r1_prod': 'v4 KCl rep1',
       'ds1_v4_kcl50_r2_prod': 'v4 KCl rep2', 'ds1_v4_kcl50_r3_prod': 'v4 KCl rep3',
       'ds1_v3_mg10_r1_prod': 'v3 KCl+Mg rep1', 'ds1_v4_mg10_r1_prod': 'v4 KCl+Mg rep1',
       'ds1_v4_mg10_r2_prod': 'v4 KCl+Mg rep2', 'ds1_v4_mg10_r3_prod': 'v4 KCl+Mg rep3'}

bd = pd.read_csv('korb_ds1_bend_timeseries.csv')
Zd = dict(np.load('ds1_hbond21.npz'))
RESd = list(Zd['res']); seld = [RESd.index(r) for r in range(18, 23)]

pbc = pd.concat([pd.read_csv(f) for f in
                 [f'{HOST}/pbc_v3_kcl.csv', f'{HOST}/pbc_v3_mg.csv',
                  f'{HOST}/pbc_v4_kcl.csv', f'{HOST}/pbc_v4_mg.csv',
                  'pbc_v4_kcl50_r1.csv', 'pbc_v4_mg10_r1.csv']])
pbc['run2'] = pbc.run.map(TAG)
pbc = pbc[pbc.run2.isin(RUNS)]
pbc['t_ns'] = [ds1_times(r)[f] for r, f in zip(pbc.run2, pbc.frame)]
pbc = pbc[pbc.t_ns <= TMAX + 1e-4]

CKCL, CMG = '#5B3A8C', '#117733'
fig = plt.figure(figsize=(6.0, 3.2))
gs = fig.add_gridspec(2, 8, wspace=0.16, hspace=0.30, left=0.075, right=0.945, top=0.70, bottom=0.155)
axs = np.empty((2, 8), dtype=object)
for i in range(2):
    for j, r in enumerate(RUNS):
        ax = fig.add_subplot(gs[i, j], sharey=axs[0, 0] if (i or j) else None)
        axs[i, j] = ax
        ax.set_xlim(0, TMAX)
        ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
        ax.set_xticks([0, 70, 140] if j == 0 else [70, 140])
        if i < 1: ax.tick_params(labelbottom=False)
        if j > 0: ax.tick_params(labelleft=False)
        d = bd[(bd.run == r) & (bd.protomer == 'AB'[i])]
        h = Zd[f'h|{r}']
        tg = ds1_times(r); tg = tg[tg <= TMAX + 1e-4]
        ax.fill_between(tg, 0, 180, where=(h[:, i, seld] > 5.0).any(1), step='mid',
                        color='#CC3311', alpha=0.18, lw=0, zorder=1)
        ax.plot(d.t_ns, d.bend_deg, color=CMG if 'Mg' in r else CKCL, lw=0.55, zorder=3)
    axs[i, len(RUNS)-1].text(1.30, 0.5, f'protomer {"AB"[i]}', transform=axs[i, len(RUNS)-1].transAxes,
                   rotation=270, va='center', ha='center', fontsize=7)
axs[0, 0].set_ylim(0, 178); axs[0, 0].set_yticks([0, 60, 120, 180])
ytop = axs[0, 0].get_position().y1
for j, r in enumerate(RUNS):
    p = axs[0, j].get_position()
    fig.text((p.x0 + p.x1) / 2, ytop + 0.035, 'replica ' + r[-1],
             ha='center', va='bottom', fontsize=6.2)
for (j0, j1, lab, col) in ((0, 2, '50 mM KCl', CKCL), (3, 5, '50 mM KCl + 10 mM MgCl$_2$', CMG)):
    x0 = axs[0, j0].get_position().x0; x1 = axs[0, j1].get_position().x1
    y = ytop + 0.11
    fig.text((x0 + x1) / 2, y + 0.008, lab, ha='center', va='bottom', fontsize=8, color=col)
    fig.add_artist(Line2D([x0, x1], [y, y], color='0.4', lw=0.8))
fig.supxlabel('production time (ns)', fontsize=8, y=0.012)
fig.supylabel('helix bend about Gln21/Ala22 (degrees)', fontsize=8, x=0.012)
fig.legend(handles=[Patch(fc='#CC3311', alpha=0.18, ec='none', label='backbone H-bond broken (O of 18\u201322 to N of i+4, > 5 \u00c5)'),
                    Patch(fc='0.92', ec='none', label='first 10 ns')],
           loc='upper left', bbox_to_anchor=(0.065, 1.0), ncol=2, fontsize=6.3,
           handlelength=1.4, columnspacing=1.0)
fig.canvas.draw(); r_ = fig.canvas.get_renderer()
tx = [(t, t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print('overlaps:', [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(tx) for b, bb in tx[i+1:] if ba.overlaps(bb)][:5])
fig.savefig('FigG_ds1_dimer_bending.png', dpi=460)
fig.savefig('FigG_ds1_dimer_bending.svg')
print('figV saved')
