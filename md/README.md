# Simulation systems

One directory per arm. Each holds `build/` (psfgen, solvate, autoionize and the
restraint reference), `namd/` (the equilibration and production inputs) and
`input/` (the starting coordinates, which are in this repository). Composition,
cell, seeds and run lengths are in [../docs/systems.md](../docs/systems.md).

CHARMM36m topology and parameter files are not redistributed. Put them in a
`toppar/` directory reachable from the run directory before building.

## korb-tetramer-dna

The KorB tetramer on 40 bp of operator DNA, in two arrangements that differ only
in which face each DNA-binding domain reads from. This is the central comparison.

| File | Role |
|---|---|
| `build/build_cis_hsd.tcl` | same-face system. Reads the preceding run's restart, swaps His39 to HSD, recentres, extracts per-chain inputs, then psfgen, solvate, autoionize |
| `build/build2_straddle.tcl` | alternating-face system, single-script build from the predicted model |
| `build/graded_ref.tcl` | writes the two-tier restraint reference: backbone 1.0, other solute heavy atoms 0.2, in the B column of one file |
| `namd/cis_eq.inp`, `namd/straddle_eq.inp` | minimisation plus the restraint ladder, one job each |
| `namd/cis_r1_c1.inp`, `namd/cis_r1_c2.inp` | production and its continuation chunk; replicas differ only in `outputName` and seed |
| `input/022_result_model_345.pdb` | the predicted model the alternating-face system is built from |
| `input/straddle_chains/` | per-chain psfgen inputs for that build |
| `input/cis_chains/` | the same for the same-face system, extracted from the built system for this repository (heavy atoms, caps stripped, 759 atoms per KorB chain) |

`BUILD_RECORD.md` is the build-and-validation record written at the time, for
both systems. It carries the protonation decision, the validation tables and the
note that `build_straddle.tcl` plus `resolvate.tcl` were the earlier two-step
HSP build, replaced by `build2_straddle.tcl`.

## korb-ds1-dimer-nodna

The DNA-free DS1 dimer, built to ask whether Mg2+ occupies the D4/E5/E8 patch
with no duplex competing for it.

`build/build_ds1_dimer.tcl <condition> <KCl mM> <MgCl2 mM> <n_replicas>
<padding A>` runs the whole build and is deterministic: rerunning with a larger
replica count reproduces replicas 1 to n byte for byte. As used:

```bash
vmd -dispdev text -e build_ds1_dimer.tcl -args kcl50      50  0 8 12
vmd -dispdev text -e build_ds1_dimer.tcl -args kcl50_mg10 50 10 8 12
```

`build/ref.tcl` writes the graded restraint reference per replica.
`BUILD_RECORD.md` holds the composition table, the clash audit and an explicit
statement of the arm's sampling limitation.

## kora-dimer-dna

The KorA dimer on the 20 bp *kor* box. `build/build_kora.tcl` builds the cubic
cell; `build/make_extrabonds.tcl` writes Watson-Crick restraints on the two
terminal base pairs, which are needed because the duplex is exactly the box with
no flanking pairs, so a frayed terminus opens the binding site itself.
`namd/kora_prod_rep1.inp` runs with `constraints off` and only `extraBonds on`,
so every protein and interface result from this arm is unrestrained.

## korab-quad

The 2x2 design crossing the KorB-KorB join (DS1 or DS2) with the presence of the
duplex. The two DNA systems are composites, so the build has two stages:

1. `build/build_arriving_composite.py` and `build/build_ds1_systems.py` place a
   co-folded KorA2:KorB2 complex on the duplex by superposing its KorA dimer onto
   the KorA dimer of the best KorA-plus-DNA model, then carry the DNA across.
   `build/prep_ds1.py` splits the result into CHARMM-ready segment files.
2. `build/build_arriving.tcl`, `build/build_nodna.tcl`,
   `build/korab_ds1_dna_build.tcl` and `build/korab_ds1_nodna_build.tcl` build the
   four solvated systems.

`input/` holds the four composite starting structures, and `input/donors/` the
specific predicted models they were assembled from, so the composites can be
rebuilt rather than taken on trust.

## cluster

Job management as used on Santos Dumont (Slurm, V100 GPU nodes).

| Script | Role |
|---|---|
| `run_namd.sh` | one submission; defaults to the GPU partition and the CUDA NAMD module. Pass `cpu` as the last argument for a single 48-core node instead |
| `run_queue.sh`, `node_agent.sh` | one job that keeps every GPU of a node busy by pulling tasks from a plain-text queue file. The queue can be edited while the job runs, and a finished run frees its GPU to the next task without losing the allocation |
| `submit_all.sh` | equilibration then production with `afterok`, for every replica |
| `make_replicas.sh` | writes per-replica production inputs from a template, substituting `outputName` and the velocity seed |
| `sdstatus.sh`, `sdwatch.sh`, `sdmail.py` | queue state with NAMD progress parsed from the logs, optionally mailed on an interval |
| `queue_*.txt` | the task files the quad and arriving-state campaigns were run from, including their per-system throughput predictions |

The NAMD module used is a CUDA build and must go to a GPU partition with
`--gres=gpu:1`; submitting it to a CPU partition either fails at startup or falls
back to CPU-only at several times the cost.
