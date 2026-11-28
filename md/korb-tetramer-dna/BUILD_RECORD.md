# KorB straddling tetramer + 40 bp DNA — system build

Source model: `022_result_model_345.pdb` (Boltz prediction, 4 x 89 aa + 40 bp duplex).
Cluster directory: `/scratch/unifesp/dmpi/karl.lundquist/BheKorB/tetramer_w_DNA/straddle_kcl`
Built 12 Nov 2026. SLURM job **11731208** (`sequana_cpu`, 1 node, 20 h walltime).

## Model validation (before building)

| check | result |
|---|---|
| topology | A-B = DS2 (res 24-48), B-C = DS1 (res 1-24), C-D = DS2 -> DS2-DS1-DS2 |
| RGR engagement | all four chains, R66 and R68 both within 2.9 A of DNA |
| DNA sequence | identical to the existing `kcl_150mM` system (40 bp) |
| pLDDT | protein 64.2 mean (min 39.0); DNA 86.0 |
| model clashes | 12 heavy-atom pairs < 2.0 A, all RGR/W63/N64 vs phosphate (worst 0.95 A) |

## Protonation states

PROPKA 3.5.1 was run on the straddling model and, for a method-matched comparison,
on the protein of the existing system (hydrogens and ACE/CT2 cap atoms stripped,
HSD/HSP renamed to HIS).

| group | straddling model | existing system | state used |
|---|---|---|---|
| His39 (x4) | 6.89-7.10 | 7.34-7.93 | **HSP** (unchanged) |
| His52 (x4) | 6.41-6.43 | 6.13-6.46 | **HSD** (unchanged) |
| Asp (x16) | 3.29-4.35 | 2.56-4.26 | deprotonated |
| Glu (x48) | 3.68-4.91 | 2.85-4.97 | deprotonated |
| Lys (x36) | 9.94-10.97 | 10.05-11.53 | protonated |
| Arg (x36) | 11.47-13.23 | 12.01-13.68 | protonated |
| Tyr (x8) | 10.22-11.26 | 10.11-11.56 | neutral |
| termini | - | - | ACE / CT2 caps (as existing) |

**No protonation state was changed.** His39 is the only group whose pKa sits near
physiological pH, and it is lower in the straddling model (mean 7.02) than in the
existing system (mean 7.70). The difference is not treated as real: the comparison
is a predicted model against an MD-equilibrated structure, and across all 156
shared titratable groups the model-vs-equilibrated spread reaches 1.60 pKa units
(e.g. Asp14A 4.13 vs 2.56) without any group crossing a protonation boundary.
A 0.7-unit shift on His39 is inside that noise. HSP was retained so that
protonation does not confound the straddling-vs-existing comparison.
Worth re-running PROPKA on an equilibrated snapshot as a check.

## Build

`build_straddle.tcl` (psfgen) -> `resolvate.tcl` (solvate + autoionize) -> `graded_ref.tcl`.

- Reoriented: DNA helical axis to x, then spun about x to minimise cross-section
  (solute extent 144.93 x 62.45 x 59.03 A), bounding box centred on the origin.
- CHARMM naming: DA/DC/DG/DT -> ADE/CYT/GUA/THY, OP1/OP2 -> O1P/O2P, C7 -> C5M,
  ILE CD1 -> CD.
- Patches: protein `first ACE last CT2`; DNA `first 5TER last 3TER` plus
  DEO5 on residue 1 and DEOX on residues 2-40 of each strand
  (top_all36_na.rtf defines ribo residues only).
- Dry solute: **8,680 atoms, charge -66.0000** — both identical to the existing system.
- Solvation box 168.5 x 83.5 x 80.5 A, deliberately ~3% over-sized: `solvate`
  leaves a depleted shell, so a box built at the target size would contract ~10%
  under NPT. Sizing was fit from a trial build (excluded volume 168,924 A^3).
- `autoionize -sc 0.15 -cation POT -anion CLA`; ions placed randomly, NOT seeded
  onto phosphates.

| | straddling | existing (`kcl_150mM`) |
|---|---|---|
| total atoms | 105,195 | 104,822 |
| waters | 32,089 | 31,968 |
| POT / CLA | 157 / 91 | 152 / 86 |
| net charge | +1e-5 | ~0 |
| cell after NPT (target) | 163 x 81 x 78 A | 173.5 x 87.2 x 68.1 A |
| cell volume | 1.030e6 A^3 | 1.030e6 A^3 |

## Equilibration (`straddle_eq.inp`)

Unlike `kcl_150mM/step1_kcl_eq.inp`, whose solute was already equilibrated, this
stage must relax the solute itself. Restraints are graded in the B column of
`restraints_graded.ref`: backbone (2,058 atoms) k-scale 1.0, other solute heavy
atoms (2,628) k-scale 0.2, so the RGR arginines can relieve the model clashes
while the fold and duplex are held.

1. minimise 20,000 steps, k = 1.0
2. 500 ps NPT, k = 1.0 (box contracts to correct density)
3. 1 ns NPT, k = 0.5
4. 1 ns NPT, k = 0.25
5. 1 ns NPT, k = 0.1
6. 500 ps NPT, unrestrained

4 ns total, ~8 h on one CPU node. PME 192 x 96 x 90 (~0.88 A spacing, matching
the existing system's accuracy). No extraBonds, no Mg2+.

## Addendum — PROPKA on an equilibrated ensemble (12 Nov 2026)

Check requested after the build: re-run PROPKA on snapshots from a trajectory that
has actually run, rather than on a static structure. Source: `kcl_150mM/step2_kcl_prod.dcd`
(completed 10 ns production of the existing K+/150 mM KCl system), 10 frames spanning
5.0-9.5 ns, protein heavy atoms only, caps stripped, HSD/HSP renamed to HIS.
Raw values in `pka_equilibrated_his.csv`; per-frame PROPKA output in `propka_equilibrated_frames/`.

| | His39 | His52 |
|---|---|---|
| mean +/- sd (n = 40 chain-frames) | **6.62 +/- 0.38** | 6.42 +/- 0.45 |
| range | 6.15-7.18 | 5.57-7.35 |
| frames above pH 7.4 | **0 / 40** | 0 / 40 |
| per-chain mean | A 6.23, B 6.39, C 6.94, D 6.91 | - |

No other titratable group came near a boundary in any frame.

**This overturns the static-structure value, not the straddling model.** The starting
structure gave His39 = 7.34-7.93, but after 10 ns of dynamics the ensemble sits a full
pKa unit lower and never once exceeds pH 7.4. The straddling model's 6.89-7.10 is
therefore closer to the equilibrated answer than the number it was compared against.

Consequence: **HSP at His39 is the minority species in both systems** — at the ensemble
mean pKa of 6.62, His39 is ~14% protonated at pH 7.4 and ~29% at pH 7.0. His39 is not a
solvent-exposed spectator: it lies in the DS2 interface, 2.6-4.1 A from a neighbouring
chain in all four chains of the equilibrated structure, so the spurious +1 sits at a
protein-protein interface rather than in bulk solvent.

**SUPERSEDED — both systems were rebuilt with His39 = HSD.** The initial decision was to
leave both as HSP and record it as a limitation. Karl overruled that on the grounds that
His39 sits in the DS2 oligomerisation interface and a spurious +1 there risks perturbing
an oligomerisation contact — which is the very thing these simulations are measuring. All
jobs were cancelled on 12 Nov 2026 and both systems rebuilt with HSD. See the
"Rebuild with His39 = HSD" section below.


## Rebuild with His39 = HSD (12 Nov 2026) and run status (13 Nov 2026, 11:58 -03)

Both tetramer+DNA systems were rebuilt through the identical psfgen -> solvate ->
autoionize route, which also removed the previous asymmetry of one system being
CHARMM-GUI-built and the other psfgen-built.

| | cis (`cis_kcl_hsd`) | straddle (`straddle_kcl`) |
|---|---|---|
| dry solute | 8,676 atoms, -70.0000 e | 8,676 atoms, -70.0000 e |
| total atoms | 104,527 | 105,183 |
| POT / CLA | 160 / 90 | 161 / 91 |
| HSP remaining | 0 | 0 |
| PME grid | 200 x 100 x 80 | 192 x 96 x 90 |
| solute source | last frame of the 10 ns HSP production run | Boltz model 022_result_model_345 |

Equilibration (both COMPLETED on GPU): cis 2 h 04 min, straddle 2 h 43 min.
The oversized solvation boxes contracted onto target as designed:

| | solvated at | after NPT | target |
|---|---|---|---|
| cis | 179.24 x 90.05 x 70.31 | **173.39 x 87.10 x 68.01** | 173.59 x 87.21 x 68.09 (0.3% low) |
| straddle | 168.5 x 83.5 x 80.5 | **163.48 x 81.01 x 78.10** | 163 x 81 x 78 (0.4% high) |

The straddling model's 12 sub-2.0 A clashes were fully resolved: after the graded
minimisation there are zero protein-DNA heavy-atom contacts below 2.0 A.

Production (all six replicas start from their equilibration restart with fresh
Maxwell-Boltzmann velocities and distinct seeds):

| replica | hardware | job | progress at 13 Nov 11:58 | rate |
|---|---|---|---|---|
| cis rep1 | GPU | 11731279 | 24.65 / 37 ns (chunk 1 of 3) | 36.2 ns/day |
| straddle rep1 | GPU | 11731282 | 23.42 / 37 ns (chunk 1 of 3) | 35.8 ns/day |
| cis rep2 | CPU | 11731285 | 5.20 / 20 ns | 11.0 ns/day |
| cis rep3 | CPU | 11731289 | 4.84 / 20 ns | 11.2 ns/day |
| straddle rep2 | CPU | 11731287 | not started (AssocMaxJobsLimit) | - |
| straddle rep3 | CPU | 11731291 | not started (AssocMaxJobsLimit) | - |

All four running jobs sit at 300.7-303.2 K with no errors in any log.

`traj_strided/` holds reduced copies for local inspection only — production chunks at
500 ps spacing (every 5th frame), equilibration at 100 ps (every 10th). Full-resolution
100 ps DCDs stay on the cluster.

Superseded files kept for provenance: `build_straddle.tcl` and `resolvate.tcl` are the
original HSP two-step build; `build2_straddle.tcl` is the HSD rebuild that produced the
current psf/pdb. `pka_comparison.csv` compares the HSP-era model against the HSP-era
equilibrated structure and is retained as the record that motivated the pKa check.
