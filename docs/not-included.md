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

## Ranked shortlists and the ensembles behind them

`prediction/selection/sets/` carries, for each selection, the manifest of every
exported model and the top-ranked structure. The rest of each shortlist, five to
sixteen further PDB files per set, is not here; the manifest names each one and
the export script in the same directory regenerates it from the ensemble. The
sets and their scripts:

| Set | Export script | What it selects |
|---|---|---|
| `tetramer_strfree60_hooks4_clashfree` | `export_s20_filtered.py` | first pass, 4.5 A any-atom hooks |
| `tetramer_strfree60_strict` | `export_s20_strict.py` | guanidinium insertion at 3.5 A, all clashes counted, three tiers |
| `tetramer_strfree60_hookclean` | `export_tet_final.py` | the ensemble's ceiling of three clean hooks |
| `tetramer_strfree60_clean4` | not recovered | four clean hooks of four, where the ensemble reaches it; the manifest carries the full metric row for all 6 |
| `hexamer_alt100_best` | not recovered | hooks and clashes only, before the duplex tests; 8 models |
| `hexamer_alt100_dnaok` | `export_hex_refilt.py` | the same arm after duplex integrity and fold-back |
| `hexamer_v2_best`, `tetramer42_best` | `export_dec1_best.py` | the 1 December arms |
| `dimer_DS1_best` | `prediction/screening/ds_state_tables.py` | top eight strict-DS1 models by ipTM from the restrained and the unrestrained 40 bp run; `trw40_rank02_model50` became the simulated system |

Two of the export cells were not saved and are marked "not recovered" above. The
manifests they wrote are included and name both the filter and every model, so
the selection is documented even where the few lines that copied the files are
not.

The ensembles themselves stay out for the reason given below: the 100-model
hexamer v2 batches, the 60 bp free-terminal tetramer, the 195-model restrained
trw40 run and the 500-model unrestrained 40 bp run are a few gigabytes together.
The per-model screening tables in `results/prediction/` summarise every one of
them.

## Planning tables

`results/planning/` and `analysis/planning/` hold two cost models, for a DS1/DS2
PMF and for the truncated-fragment version of the same calculation. They are
allocation arithmetic rather than results, and they are here because they are the
reason no free-energy calculation was run.

## Third-party files

CHARMM36m topology and parameter files are not redistributed. Neither are the
PDFs of published papers held in the project folder.
