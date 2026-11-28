# What is not here, and why

The repository carries the final version of each build, script and table. Earlier
generations of the same thing are left out. This file records what was dropped so
that nothing disappears silently; everything listed still exists in the project
folders and the session artifact store.

## Superseded simulation systems

| Left out | Superseded by | Reason |
|---|---|---|
| `eq_attempt3` tetramer (CHARMM-GUI, Mg2+-neutralised, extraBonds) | the K+/150 mM KCl systems | 95% of the Mg2+ sat within 5 A of DNA at about 1.3 M local, 36 of 39 ions never changed partner phosphate oxygen over 10 ns with no restraints at all. With standard 12-6 Mg2+ that condensed layer is a build-time input, not an equilibrated property. The real deficiency was too little K+ (52 mM bulk against 200-900 mM physiological), not excess Mg2+ |
| `kcl_150mM` tetramer (K+ but His39 = HSP) | `cis_kcl_hsd` | PROPKA on 10 equilibrated snapshots put His39 at 6.62 +/- 0.38, a full unit below the static-structure value that justified HSP, with zero of 40 chain-frames above pH 7.4. His39 sits in the DS2 interface, 2.6 to 4.1 A from a neighbouring chain, so a spurious +1 there risks perturbing an oligomerisation contact. Both tetramer systems were rebuilt |
| `bhekorb_apo_2`, the DNA-free tetramer control | the DS1 dimer arm | the apo tetramer answered the DNA-dependence question at 5 to 15 ns; the ionic-condition question moved to dimers, which are smaller and directly comparable to the H-NS work |
| `kora_dimer_DNA`, built from an AlphaFold 3 model | `kora_dimer_DNA_b250` | rebuilt from Boltz-2 model 250 once a 500-model ensemble of the same composition existed |
| the HSP two-step straddle build (`build_straddle.tcl` plus `resolvate.tcl`) | `build2_straddle.tcl` | same protonation correction; the single-script build also removed the CHARMM-GUI versus psfgen asymmetry between the two tetramer systems |
| `BheKorB_dimer`, `TurB` | not superseded, out of scope | earlier systems from adjacent questions, not part of this manuscript |

## Superseded scripts

- `check_ensemble.py` is kept because it still produces the confidence, hook and
  curvature columns, but its topology call is superseded by `rod_screen.py`,
  which examines every chain pair instead of only consecutive chain IDs.
- Iterated figure scripts: the current generator for each figure is listed in
  `figures/README.md`. Earlier ones (`figD_src.py`, `figY_relabel.py`,
  `figs_ds1.py`, `figs_ds1_u.py`) are not included. In particular, do not fall
  back to `figs_ds1.py` for the DS1 dimer figures: it produces the eight-replica
  version with periodic-image ticks, which was replaced by the six-replica
  `figF_v4.py` and `figG_v4.py`.
- Incremental patch scripts that were applied to a figure composer and then
  folded into it (`figz/p6.py` through `p19.py`, `patch2.py` through `patch5.py`)
  are not included; `compose.py` already contains their effect.
- Lineage-extracted duplicates (files prefixed `_lin_`) of scripts that are here
  under their own names.
- `iface_detail.py` and `iface_detail2.py`, superseded by `iface_detail3.py`.

## Manuscript tooling

About eighty one-off scripts that edit the manuscript `.docx` with tracked
changes (`apply2.py` through `apply18.py`, `swapall.py`, `renum.py`, `verify.py`
and the rest) are not included. They operate on a document, not on the science,
and each is specific to one edit of one version.

## Data too large for Git

- Trajectories. Full resolution is 100 ps per frame, about 1.4 GB per 110 ns
  replica; strided inspection copies are 0.2 to 0.5 ns per frame.
- Solvated systems: PSF plus PDB plus restart files, roughly 20 to 40 MB per
  system, plus restraint references.
- Prediction ensembles: several thousand models, about 2 GB, under
  `KorA/Boltz2/raw_ensembles/` and `boltz2results/`. The repository ships the
  specific models that became MD systems, and the per-model screening tables that
  summarise the ensembles.
- Tachyon scene files from the structural figures (about 110 MB), which
  `render.py` regenerates. The rendered panel PNGs are included, so the
  composition step runs without VMD.

## Third-party files

CHARMM36m topology and parameter files are not redistributed. Neither are the
PDFs of published papers held in the project folder.
