"""Interface RMSD for the quad systems and the KorA dimer replicas, referenced to
the 10 ns frame rather than to frame 0. A frame-0 reference absorbs the
relaxation away from the predicted starting geometry and hides later drift.
Writes interface_rmsd_ref10ns.csv.
"""
import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis.distances import distance_array
from MDAnalysis.analysis.rms import rmsd as rmsd_fn

BB_P = "name N CA C O"
BB_N = "name P O5' C5' C4' C3' O3'"

systems = {"korab_arriving": ("DS2 join, +DNA", 200), "korab_ds1_dna": ("DS1 join, +DNA", 200),
           "korab_ds1_nodna": ("DS1 join, no DNA", 266), "korab_nodna": ("DS2 join, no DNA", 317)}

d = {
    "korab_arriving_nowat.psf": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_nowat.psf",
    "korab_arriving_prod.dcd": KORAB_DATA + "/korab_quad/strided_26nov/korab_arriving_prod.dcd",
    "korab_ds1_dna_nowat.psf": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_nowat.psf",
    "korab_ds1_dna_prod.dcd": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_dna_prod.dcd",
    "korab_ds1_nodna_nowat.psf": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_nodna_nowat.psf",
    "korab_ds1_nodna_prod.dcd": KORAB_DATA + "/korab_quad/strided_26nov/korab_ds1_nodna_prod.dcd",
    "korab_nodna_nowat.psf": KORAB_DATA + "/korab_quad/strided_26nov/korab_nodna_nowat.psf",
    "korab_nodna_prod.dcd": KORAB_DATA + "/korab_quad/strided_26nov/korab_nodna_prod.dcd",
    "kora_rep1_nowat.psf": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    "kora_rep1_prod.dcd": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_prod.dcd",
    "kora_rep2_nowat.psf": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    "kora_rep2_prod.dcd": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep2_prod.dcd",
    "kora_rep3_nowat.psf": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    "kora_rep3_prod.dcd": KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep3_prod.dcd",
}

qdefs = [("KorB–KorB join", "segid PROA", "segid PROB"),
         ("KorA–KorB (A·C)", "segid PROA", "segid PROC"),
         ("KorA–KorB (B·D)", "segid PROB", "segid PROD"),
         ("KorA–KorA", "segid PROC", "segid PROD"),
         ("KorA–DNA", "segid PROC PROD", "segid DNAA DNAB"),
         ("KorB–DNA", "segid PROA PROB", "segid DNAA DNAB")]

kdefs = [("KorA–KorA", "segid PROA", "segid PROB"),
         ("KorA–DNA (A)", "segid PROA", "segid DNAA DNAB"),
         ("KorA–DNA (B)", "segid PROB", "segid DNAA DNAB")]


def iface_rmsd3(u, sel1, sel2, dt, label, ref_t=10.0, cutoff=10.0):
    iref = int(round(ref_t / dt)) - 1
    if iref >= len(u.trajectory): return None
    u.trajectory[iref]; box0 = u.trajectory.ts.dimensions
    g1 = u.select_atoms(f"({sel1}) and not name H*"); g2 = u.select_atoms(f"({sel2}) and not name H*")
    if len(g1) == 0 or len(g2) == 0: return None
    D = distance_array(g1.positions, g2.positions, box=box0)
    r1 = sorted(set(g1[np.where(D.min(axis=1) < cutoff)[0]].resindices.tolist()))
    r2 = sorted(set(g2[np.where(D.min(axis=0) < cutoff)[0]].resindices.tolist()))
    if not r1 or not r2: return None

    def bb(idx, nucleic):
        ag = u.atoms[np.isin(u.atoms.resindices, idx)]
        return ag.select_atoms(BB_N if nucleic else BB_P)

    a1 = bb(r1, "DNA" in sel1); a2 = bb(r2, "DNA" in sel2)
    subs = [ag.select_atoms(f"segid {seg.segid}") for ag in (a1, a2) for seg in ag.segments]
    subs = [s_ for s_ in subs if len(s_)]

    def stack():
        box = u.trajectory.ts.dimensions[:3]; anchor = subs[0].positions.mean(axis=0)
        return np.vstack([s_.positions - np.round((s_.positions.mean(axis=0) - anchor) / box) * box for s_ in subs])

    u.trajectory[iref]; ref = stack(); ref = ref - ref.mean(axis=0)
    out = []
    for ts in u.trajectory:
        mob = stack(); mob = mob - mob.mean(axis=0)
        out.append({"label": label, "t_ns": dt * (ts.frame + 1), "irmsd": rmsd_fn(mob, ref, center=False, superposition=True), "n_res": len(r1) + len(r2)})
    return pd.DataFrame(out)


res = []
for s in systems:
    u = mda.Universe(d[f"{s}_nowat.psf"], d[f"{s}_prod.dcd"])
    hasDNA = len(u.select_atoms("nucleic")) > 0
    for l_, s1, s2 in qdefs:
        if "DNA" in l_ and not hasDNA: continue
        r_ = iface_rmsd3(u, s1, s2, 0.2, l_)
        if r_ is not None: r_["system"] = s; res.append(r_)
Q10 = pd.concat(res)

res = []
for rp in [1, 2, 3]:
    u = mda.Universe(d[f"kora_rep{rp}_nowat.psf"], d[f"kora_rep{rp}_prod.dcd"])
    for l_, s1, s2 in kdefs:
        r_ = iface_rmsd3(u, s1, s2, 0.5, l_); r_["system"] = f"rep{rp}"; res.append(r_)
K10 = pd.concat(res)

all10 = pd.concat([Q10.assign(campaign="korab_quad"), K10.assign(campaign="kora_dimer_DNA")])
all10.to_csv("interface_rmsd_ref10ns.csv", index=False)