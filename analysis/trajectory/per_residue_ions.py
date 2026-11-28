"""Per-residue ion occupancy: probability that a K+, Cl- or Mg2+ sits within 6 A
of each residue, for the DS1 dimer conditions.
Writes korb_per_residue_ion_probability.csv.
"""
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


import numpy as np, matplotlib.pyplot as plt, pandas as pd
out=np.load(_os.path.join(RESULTS, "pion.npy"),allow_pickle=True).item()
Kseq="MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT"
names=list(out.keys()); x=np.arange(1,90)
cols={'MG':'#d95f02','POT':'#404040','CLA':'#2171b5'}
lab={'MG':'Mg$^{2+}$','POT':'K$^+$','CLA':'Cl$^-$'}
rows=[]
for nm in names:
    P,nf,nc=out[nm]
    for ion,arr in P.items():
        m=(arr/nf).mean(axis=0)
        for i in range(89): rows.append(dict(run=nm,ion=lab[ion],resid=i+1,res=Kseq[i],P=m[i]))
pd.DataFrame(rows).to_csv('korb_per_residue_ion_probability.csv',index=False)