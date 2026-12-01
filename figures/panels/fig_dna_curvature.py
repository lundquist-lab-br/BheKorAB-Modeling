"""Radius of curvature over 20 bp: simulations beside predictions.

Five groups, each a strip of per-frame or per-model radii with the median
marked: the KorA dimer and both tetramer architectures from MD, then the
tetramer and hexamer predictions, with the nucleosomal superhelix radius drawn
as a reference line. Reads curv_md.csv, curv_md_tetramer.csv and
curv_models.csv; writes dna_curvature.png.

The shared `style.apply_figure_style` already opens the frame, so the explicit
frame call of the original cell is dropped here.
"""
from style import META_GREY, apply_figure_style

import pandas as pd, numpy as np, matplotlib.pyplot as plt
apply_figure_style(sizes=(9,8,7))
mod = pd.read_csv('curv_models.csv'); mdk = pd.read_csv('curv_md.csv'); mdt = pd.read_csv('curv_md_tetramer.csv')
groups = [('KorA dimer MD\n20 bp', mdk.R.values, 'sim'),
          ('KorB tetramer MD\ncis, 40 bp', mdt[mdt.arch=='cis'].R.values, 'sim'),
          ('KorB tetramer MD\nstraddle, 40 bp', mdt[mdt.arch=='str'].R.values, 'sim'),
          ('Tetramer models\n60 bp', mod[mod.src.str.startswith('tet')].R.values, 'pred'),
          ('Hexamer models\n100 bp', mod[mod.src.str.startswith('hex')].R.values, 'pred')]
fig, ax = plt.subplots(figsize=(6.6, 3.6))
rng = np.random.default_rng(0)
SIM, PRED = META_GREY, '#C2452D'
for i,(lab,v,kind) in enumerate(groups):
    c = SIM if kind=='sim' else PRED
    ax.scatter(rng.normal(i, 0.075, len(v)), v, s=3.5, alpha=.18, color=c, linewidths=0, zorder=2)
    ax.plot([i-.26, i+.26], [np.median(v)]*2, color='k', lw=1.8, zorder=4)
    ax.text(i, np.median(v)+9, '%.0f' % np.median(v), ha='center', fontsize=7, zorder=5)
ax.axhline(42, color='#4878A8', ls='--', lw=1, zorder=1)
ax.text(4.46, 20, 'nucleosomal superhelix', color='#4878A8', ha='right', fontsize=7)
ax.set_xticks(range(5)); ax.set_xticklabels([g[0] for g in groups])
ax.set_ylabel('radius of curvature over 20 bp (Å)')
ax.set_title('Hexamer DNA bending matches the KorB tetramer simulations;\nthe tetramer predictions are the outlier, bending less than MD')
ax.set_ylim(0, 300); ax.margins(x=.07)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],marker='o',ls='',color=SIM,label='simulation'),
                   Line2D([],[],marker='o',ls='',color=PRED,label='prediction')],
          loc='upper right', frameon=False)
fig.tight_layout(); fig.savefig('dna_curvature.png', dpi=300)
for lab,v,_ in groups:
    print('%-32s median %5.0f  q10 %5.0f  q90 %5.0f  n=%d' % (lab.replace('\n',' '), np.median(v), np.quantile(v,.1), np.quantile(v,.9), len(v)))
