import sys
sys.path.insert(0, 'ana')
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
from style import apply_figure_style
apply_figure_style()
import matplotlib as _mpl; _mpl.rcParams['svg.fonttype']='none'

ion = pd.read_csv('korb_ds1_ion_occupancy.csv')
conc = pd.read_csv('korb_ds1_ion_concentration.csv').rename(columns={'shell_conc_M': 'local_conc_M'})
MGRUNS = ['v4 KCl+Mg rep1', 'v4 KCl+Mg rep2', 'v4 KCl+Mg rep3']
KRUNS = ['v4 KCl rep1', 'v4 KCl rep2', 'v4 KCl rep3']
seq = "MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT"

def prof(runs, ionname, cut=5.0):
    d = ion[(ion.run.isin(runs)) & (ion.ion == ionname) & (ion.cutoff_A == cut)]
    g = d.groupby(['run', 'resid']).occupancy.mean()
    m = g.groupby('resid').mean(); lo = g.groupby('resid').min(); hi = g.groupby('resid').max()
    return (m.reindex(range(1, 90)).values, lo.reindex(range(1, 90)).values, hi.reindex(range(1, 90)).values)

CMG2, CK, CCL = '#882255', '#0072B2', '#009E73'
res = np.arange(1, 90)
mA, _, _ = prof(MGRUNS, 'MG')
acidic = [i for i in range(89) if seq[i] in 'DE'] + [88]
top6 = np.argsort(mA)[::-1][:6]
print('Mg occupancy: acidic+C-term share %.2f, top six %s share %.2f'
      % (mA[acidic].sum()/mA.sum(), [f'{seq[r]}{r+1}' for r in top6], mA[top6].sum()/mA.sum()))
print('buckle 18-25 share %.4f' % (mA[17:25].sum()/mA.sum()))
c2 = conc.copy()
for i in ('MG', 'POT', 'CLA'):
    d = c2[c2.ion == i]
    print(i, 'shell mM %.0f-%.0f  bulk mM %.0f-%.0f'
          % (d.local_conc_M.min()*1000, d.local_conc_M.max()*1000,
             d.bulk_conc_M.min()*1000, d.bulk_conc_M.max()*1000))

w = 0.26
fig = plt.figure(figsize=(7.4, 4.2))
axA = fig.add_axes([0.085, 0.655, 0.86, 0.285])
axB = fig.add_axes([0.085, 0.415, 0.86, 0.185])
axC = fig.add_axes([0.085, 0.085, 0.30, 0.195])
for ax, (runs, ionname, col, lab) in zip(
        (axA, axB), ((MGRUNS, 'MG', CMG2, 'Mg$^{2+}$, three KCl + MgCl$_2$ replicates'),
                     (MGRUNS + KRUNS, 'POT', CK, 'K$^+$, all six replicates'))):
    m, lo, hi = prof(runs, ionname)
    for (a, b) in ((18, 25), (66, 68)): ax.axvspan(a-0.5, b+0.5, color='0.90', lw=0, zorder=0)
    ax.fill_between(res, lo, hi, color=col, alpha=0.22, lw=0, zorder=2)
    ax.vlines(res, 0, m, color=col, lw=1.1, zorder=3)
    ax.set_xlim(0.5, 89.5); ax.set_ylim(0, 0.15)
    ax.set_ylabel('occupancy\nwithin 5 \u00c5', fontsize=7)
    ax.set_title(lab, loc='left', fontsize=7.5, color=col, pad=3)
axA.tick_params(labelbottom=False); axB.set_xlabel('residue', fontsize=7.5, labelpad=2)
_rs = sorted(top6)
_dx = [0.0]*len(_rs)
for k in range(1, len(_rs)):
    if _rs[k] - _rs[k-1] <= 2:          # adjacent residues, pull the labels apart
        _dx[k-1] -= 7.0; _dx[k] += 7.0
for k, r in enumerate(_rs):
    axA.annotate(f'{seq[r]}{r+1}', (r+1, mA[r]), textcoords='offset points',
                 xytext=(_dx[k], 3 + 9 * (k % 2)), ha='center', fontsize=6, color='0.15')
axA.text(21.5, 0.139, 'buckle', ha='center', fontsize=6, color='0.45')
axA.text(67, 0.139, 'RGR', ha='center', fontsize=6, color='0.45')
for i, (ionname, col) in enumerate((('MG', CMG2), ('POT', CK), ('CLA', CCL))):
    d = c2[c2.ion == ionname]
    axC.bar(i-w/2, d.local_conc_M.mean()*1000, w, color=col, zorder=3)
    axC.bar(i+w/2, d.bulk_conc_M.mean()*1000, w, color=col, alpha=0.35, zorder=3)
    axC.plot([i-w/2]*len(d), d.local_conc_M*1000, 'o', ms=2.2, color='0.2', zorder=4)
axC.set_xticks(range(3)); axC.set_xticklabels(['Mg$^{2+}$', 'K$^+$', 'Cl$^-$'], fontsize=7)
axC.set_ylabel('concentration (mM)', fontsize=7); axC.set_ylim(0, 85)
axC.set_title('within 5 \u00c5 (solid) vs whole box (pale)', loc='left', fontsize=6.8, pad=3)
fig.text(0.44, 0.265, 'Mg$^{2+}$ is the only ion enriched at the protein surface, and only\nabout twofold. K$^+$ and Cl$^-$ are depleted relative to bulk.\nThe box holds five Mg$^{2+}$ ions, so per-residue occupancies are\nsparse by construction. The band spans the three replicates.',
         fontsize=7, va='top', color='0.25')
fig.canvas.draw(); r_ = fig.canvas.get_renderer()
tx = [(t, t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print('overlaps:', [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(tx) for b, bb in tx[i+1:] if ba.overlaps(bb)][:5])
fig.savefig('FigH_ion_occupancy.png', dpi=300)
fig.savefig('FigH_ion_occupancy.svg')
print('figU saved')
