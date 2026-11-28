import os as _os
KORAB_DATA = _os.environ.get("KORAB_DATA", _os.path.expanduser("~/KorAB"))
KORAB_VMD = _os.environ.get("KORAB_VMD", "/Applications/VMD.app/Contents/vmd")

import sys, os
sys.path.insert(0, '.')
import MDAnalysis as mda, numpy as np, pandas as pd, warnings
from MDAnalysis.lib.distances import distance_array, capped_distance
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw, ImageFont
import matplotlib.font_manager as fm
warnings.filterwarnings('ignore')

# --- style helper ---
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
    rc = {"font.family": "sans-serif", "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
          "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick, "axes.linewidth": 0.6,
          "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
          "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": boxed, "axes.spines.right": boxed,
          "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none", "axes.grid": bool(grid),
          "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": "tight",
          "axes.titleweight": "normal", "axes.titlelocation": "left", "axes.labelweight": "normal",
          "lines.linewidth": 1.2, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42}
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)

apply_figure_style()

# --- trajectory time axis ---
NSAVC = 50000
DT = 2e-6  # ns per step
TET = {
    'cis rep1':      [(1100, 50000), (500, 55050000)],
    'cis rep2':      [(1100, 50000), (500, 55050000)],
    'cis rep3':      [(1100, 50000), (500, 55050000)],
    'straddle rep1': [(1222, 50000), (35, 61150000), (343, 62900000)],
    'straddle rep2': [(1164, 50000), (500, 58250000)],
    'straddle rep3': [(391, 50000), (831, 19600000), (333, 61150000), (10, 77800000), (35, 78300000)],
}

def tet_times(rep):
    out = []
    stride = 5
    for nset, istart in TET[rep]:
        nkeep = (nset + stride - 1) // stride
        out.append((istart + stride * NSAVC * np.arange(nkeep)) * DT)
    return np.concatenate(out)

# --- analysis ---
D = KORAB_DATA + "/BheKorB_tetramer_w_DNA/strided_23nov"
TMAX = 160.0
PROT = ['PROA', 'PROB', 'PROC', 'PROD']
IFACE = {'DS2 A-B': ('PROA', 'PROB'), 'DS1 B-C': ('PROB', 'PROC'), 'DS2 C-D': ('PROC', 'PROD')}
REPS = {}
for r in (1, 2, 3):
    REPS[f'cis rep{r}'] = ('cis_nowat.psf', f'cis_rep{r}.dcd')
for r in (1, 2, 3):
    REPS[f'straddle rep{r}'] = ('straddle_nowat.psf', f'str_rep{r}.dcd')
EQ = {'cis': ('cis_nowat.psf', 'cis_eq.dcd'), 'straddle': ('straddle_nowat.psf', 'str_eq.dcd')}

ref = {}
for s, (psf, dcd) in EQ.items():
    u = mda.Universe(f'{D}/{psf}', f'{D}/{dcd}')
    hv = {p: u.select_atoms(f'segid {p} and not name H*') for p in PROT}
    acc = {k: np.zeros((89, 89)) for k in IFACE}
    n = 0
    for ts in u.trajectory[-10:]:
        n += 1
        for k, (a, b) in IFACE.items():
            pr = capped_distance(hv[a].positions, hv[b].positions, 4.5, return_distances=False)
            m = np.zeros((89, 89), bool)
            m[hv[a].resids[pr[:, 0]] - 1, hv[b].resids[pr[:, 1]] - 1] = True
            acc[k] += m
    ref[s] = {k: (v / n) >= 0.5 for k, v in acc.items()}

rgr_rows = []
fp_rows = []
ret_rows = []
pooled = {}
NF = {}
RES = list(range(16, 25))

for rep, (psf, dcd) in REPS.items():
    s = rep.split()[0]
    tfull = tet_times(rep)
    keep = tfull <= TMAX + 1e-4
    tt = tfull[keep]
    nfr = len(tt)
    u = mda.Universe(f'{D}/{psf}', f'{D}/{dcd}')
    assert len(u.trajectory) == len(tfull), (rep, len(u.trajectory), len(tfull))
    hv = {p: u.select_atoms(f'segid {p} and not name H*') for p in PROT}
    g68 = {p: u.select_atoms(f'segid {p} and resid 68 and name NE NH1 NH2') for p in PROT}
    g66 = {p: u.select_atoms(f'segid {p} and resid 66 and name NE NH1 NH2') for p in PROT}
    acc_ = u.select_atoms('(resname ADE GUA and name N3) or (resname THY CYT and name O2)')
    dna = u.select_atoms('nucleic and not name H*')
    bp = np.where(dna.segids == 'DNAA', dna.resids, 41 - dna.resids)
    occ_fp = np.zeros((nfr, 4, 41), bool)
    cm = {k: np.zeros((nfr, 89, 89), bool) for k in IFACE}
    i = 0
    for fi, ts in enumerate(u.trajectory):
        if not keep[fi]:
            continue
        t = tfull[fi]
        box = ts.dimensions
        for j, p in enumerate(PROT):
            rgr_rows.append((rep, t, p[-1],
                             distance_array(g68[p].positions, acc_.positions, box=box).min(),
                             distance_array(g66[p].positions, acc_.positions, box=box).min()))
            pr = capped_distance(g68[p].positions, dna.positions, 4.5, box=box, return_distances=False)
            if len(pr):
                occ_fp[i, j, np.unique(bp[pr[:, 1]])] = True
        for k, (a, b) in IFACE.items():
            pr = capped_distance(hv[a].positions, hv[b].positions, 4.5, box=box, return_distances=False)
            if len(pr):
                cm[k][i, hv[a].resids[pr[:, 0]] - 1, hv[b].resids[pr[:, 1]] - 1] = True
        i += 1
    assert i == nfr
    m10 = tt > 10
    NF[rep] = int(m10.sum())
    o = occ_fp[m10].mean(0)
    for j, p in enumerate('ABCD'):
        for b in range(1, 41):
            fp_rows.append((rep, p, b, round(float(o[j, b]), 3), True))
    for k in IFACE:
        for t_, x in zip(tt, cm[k][:, ref[s][k]].mean(1)):
            ret_rows.append((rep, k, t_, x))
        pooled[f'{rep}|{k}'] = cm[k][m10].mean(0)
    print(rep, 'frames', nfr, 'ns', round(tt[-1], 1), 'after10ns', NF[rep], flush=True)

rgr = pd.DataFrame(rgr_rows, columns=['replica', 't_ns', 'protomer', 'arg68_A', 'arg66_A'])
rgr.to_csv('korb_rgr_timeseries.csv', index=False)
fpd = pd.DataFrame(fp_rows, columns=['replica', 'protomer', 'bp', 'arg68_occupancy_4.5A', 'after_10ns'])
fpd.to_csv('korb_arg68_footprint.csv', index=False)
ret = pd.DataFrame(ret_rows, columns=['replica', 'interface', 't_ns', 'frac_start_contacts'])
ret.to_csv('korb_interface_retention.csv', index=False)

out = {}
for s in ('cis', 'straddle'):
    reps = [f'{s} rep{r}' for r in (1, 2, 3)]
    w = np.array([NF[r] for r in reps], float)
    w /= w.sum()
    for k in IFACE:
        out[f'{s}|{k}'] = sum(wi * pooled[f'{r}|{k}'] for wi, r in zip(w, reps))
        out[f'ref|{s}|{k}'] = ref[s][k]
np.savez_compressed('pooled23.npz', **out)

# --- Figure X panel A: RGR stability ---
CSYS = {'cis': '#5B3A8C', 'straddle': '#1B9E77'}
cmap = LinearSegmentedColormap.from_list('occ', ['#FFFFFF', '#C6DBEF', '#6BAED6', '#2171B5', '#08306B'])
REPL = [f'{s} rep{r}' for s in ('cis', 'straddle') for r in (1, 2, 3)]
XMAX = {r: float(np.ceil(rgr[rgr.replica == r].t_ns.max() / 10) * 10) for r in REPL}
C68, C66 = '#0072B2', '#E69F00'

def replica_grid(figsize=(7.4, 5.2), ylab=''):
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(4, 6, width_ratios=[XMAX[r] for r in REPL], wspace=0.10, hspace=0.26,
                          left=0.075, right=0.945, top=0.825, bottom=0.09)
    axs = np.empty((4, 6), dtype=object)
    for i in range(4):
        for j in range(6):
            axs[i, j] = fig.add_subplot(gs[i, j], sharey=axs[0, 0] if (i or j) else None)
            ax = axs[i, j]
            ax.set_xlim(0, XMAX[REPL[j]])
            ax.axvspan(0, 10, color='0.92', lw=0, zorder=0)
            ax.set_xticks([t for t in (0, 50, 100, 150) if t <= XMAX[REPL[j]]])
            if i < 3:
                ax.tick_params(labelbottom=False)
            if j > 0:
                ax.tick_params(labelleft=False)
        axs[i, 5].text(1.22, 0.5, f'protomer {"ABCD"[i]}', transform=axs[i, 5].transAxes,
                       rotation=270, va='center', ha='center', fontsize=7)
    ytop = axs[0, 0].get_position().y1
    for j, r in enumerate(REPL):
        p = axs[0, j].get_position()
        fig.text((p.x0 + p.x1) / 2, ytop + 0.030, f'replica {r[-1]}', ha='center', va='bottom', fontsize=7)
    for (j0, j1, lab) in ((0, 2, 'same-face model, DNA-binding domains on one face'), (3, 5, 'alternating-face model, domains on alternating faces')):
        x0 = axs[0, j0].get_position().x0
        x1 = axs[0, j1].get_position().x1
        y = ytop + 0.066
        fig.text((x0 + x1) / 2, y + 0.006, lab, ha='center', va='bottom', fontsize=8)
        fig.add_artist(Line2D([x0, x1], [y, y], color='0.4', lw=0.8))
    fig.supxlabel('production time (ns)', fontsize=8, y=0.012)
    fig.supylabel(ylab, fontsize=8, x=0.012)
    return fig, axs

fig, axs = replica_grid(ylab='minimum distance to a minor-groove acceptor (Å)')
occ_rows = []
for j, r in enumerate(REPL):
    for i, p in enumerate('ABCD'):
        d = rgr[(rgr.replica == r) & (rgr.protomer == p)]
        ax = axs[i, j]
        ax.plot(d.t_ns, d.arg66_A, color=C66, lw=0.55, zorder=2)
        ax.plot(d.t_ns, d.arg68_A, color=C68, lw=0.7, zorder=3)
        ax.axhline(3.5, color='0.35', lw=0.6, ls=(0, (2, 2)), zorder=1)
        ww = d[d.t_ns > 10]
        o68 = (ww.arg68_A < 3.5).mean()
        o66 = (ww.arg66_A < 3.5).mean()
        occ_rows.append((r, p, round(float(o68), 3), round(float(o66), 3), int(len(ww))))
        ax.text(0.02, 1.03, f'{o68:.2f}', color=C68, transform=ax.transAxes, ha='left', va='bottom', fontsize=5.5)
        ax.text(0.98, 1.03, f'{o66:.2f}', color=C66, transform=ax.transAxes, ha='right', va='bottom', fontsize=5.5)
axs[0, 0].set_ylim(2, 15.2)
axs[0, 0].set_yticks([4, 8, 12])
fig.legend(handles=[Line2D([], [], color=C68, lw=1.2, label='Arg68'),
                    Line2D([], [], color=C66, lw=1.2, label='Arg66'),
                    Line2D([], [], color='0.35', lw=0.6, ls=(0, (2, 2)), label='3.5 Å contact threshold'),
                    Patch(fc='0.92', ec='none', label='first 10 ns (not counted)')],
           loc='upper left', bbox_to_anchor=(0.065, 1.0), ncol=4, fontsize=7, handlelength=1.6, columnspacing=1.3)
fig.text(0.945, 0.972, 'numbers above each panel: fraction of frames within\n3.5 Å after 10 ns (left Arg68, right Arg66)',
         ha='right', va='center', fontsize=6, color='0.25')
fig.canvas.draw()
fig.savefig('korb_fig1_rgr_stability.png', dpi=300)
pd.DataFrame(occ_rows, columns=['replica', 'protomer', 'arg68_occ_3.5A', 'arg66_occ_3.5A', 'n_frames_after10ns']).to_csv('korb_rgr_occupancy.csv', index=False)

# --- Figure X panel B: Arg68 footprint ---
NF2 = {r: int(((rgr[rgr.replica == r].t_ns > 10).sum()) / 4) for r in REPL}

def occ_mat(rep):
    return fpd[fpd.replica == rep].pivot(index='protomer', columns='bp', values='arg68_occupancy_4.5A').loc[list('ABCD')].values

M = {}
for s in ('cis', 'straddle'):
    reps = [f'{s} rep{r}' for r in (1, 2, 3)]
    M[s] = sum(NF2[r] * occ_mat(r) for r in reps) / sum(NF2[r] for r in reps)
seqA = "ATTAAAATTATAATAATGATATTAAAATTATAATAATGAT"
figf = plt.figure(figsize=(7.4, 1.75))
for j, (s, title) in enumerate((('cis', 'same-face model, replicas 1-3'), ('straddle', 'alternating-face model, replicas 1-3'))):
    ax = figf.add_axes([0.075 + j * 0.44, 0.30, 0.385, 0.42])
    im = ax.imshow(np.ma.masked_less(M[s], 0.05), aspect='auto', cmap=cmap, vmin=0, vmax=1,
                   extent=(0.5, 40.5, 3.5, -0.5), interpolation='nearest', zorder=2)
    for b_ in range(1, 40):
        ax.axvline(b_ + 0.5, color='0.93', lw=0.3, zorder=1)
    for r_ in range(3):
        ax.axhline(r_ + 0.5, color='0.85', lw=0.4, zorder=1)
    for a_, b_ in ((0.5, 2.5), (38.5, 40.5)):
        ax.axvspan(a_, b_, color='0.88', lw=0, zorder=0)
    ax.set_yticks(range(4))
    ax.set_yticklabels(list('ABCD') if j == 0 else [], fontsize=6)
    ax.set_xticks(range(1, 41))
    ax.set_xticklabels(list(seqA), fontsize=5, family='DejaVu Sans Mono')
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
    top = ax.secondary_xaxis('top')
    top.set_xticks([1, 10, 20, 30, 40])
    top.tick_params(labelsize=6, length=2, pad=1)
    for sp in top.spines.values():
        sp.set_linewidth(0.6)
    ax.set_title(title, fontsize=7, loc='left', pad=11, color=CSYS[s])
    if j == 0:
        ax.set_ylabel('protomer', fontsize=7, labelpad=2)
    ax.set_xlabel('base pair (sequence of strand A, 5′ to 3′)', fontsize=7, labelpad=2)
cax = figf.add_axes([0.912, 0.30, 0.010, 0.42])
cb = figf.colorbar(im, cax=cax)
cb.ax.tick_params(labelsize=6, length=2)
cb.outline.set_linewidth(0.5)
cb.set_ticks([0, 0.5, 1])
figf.text(0.975, 0.51, 'fraction of frames\nArg68 within 4.5 Å', rotation=90, fontsize=6, va='center', ha='center')
figf.savefig('footprint_panel.png', dpi=300)

# --- Compose panels A + B ---
bold = ImageFont.truetype(fm.findfont(fm.FontProperties(family='DejaVu Sans', weight='bold')), 42)
a_im = Image.open('korb_fig1_rgr_stability.png').convert('RGB')
b_im = Image.open('footprint_panel.png').convert('RGB')
pad = 30
canvas = Image.new('RGB', (max(a_im.width, b_im.width), a_im.height + b_im.height + pad), 'white')
canvas.paste(a_im, (0, 0))
canvas.paste(b_im, (0, a_im.height + pad))
d = ImageDraw.Draw(canvas)
d.text((14, 6), 'A', font=bold, fill='black')
d.text((14, a_im.height + pad + 2), 'B', font=bold, fill='black')
canvas.save('FigD_dna_engagement.png', dpi=(300, 300))
print('figX', canvas.size, 'NF', NF)