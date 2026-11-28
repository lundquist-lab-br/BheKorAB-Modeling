# KorB DS1 dimer, DNA-free — MD systems for the Mg2+ question

Built 14 Nov 2026. Two conditions x 8 replicas = 16 systems, ready to run.

## What this tests

Not van der Valk's open/closed switch — KorB never samples the closed state
(0.00 of frames; the R10-to-E84/E85/E87 analogue of their closed-state salt
bridge has a 41 A minimum distance). What is left is an occupancy question:

  with no duplex competing for it, does Mg2+ occupy the D4/E5/E8 patch —
  the KorB region that aligns to H-NS Mg2+ site A (22-35) — and does
  occupying it do anything local?

The DNA-bound systems cannot answer this. In the tetramer+DNA box all 39 Mg2+
sit within 5 A of DNA in every frame, the free pool is exactly zero, and
P(Mg2+) at D4/E5/E8 is 0.00/0.00/0.01. Removing the duplex removes the sink.

## Solute

`model/ds1_dimer_oriented.pdb` — chains A+B of
`BheKorB_dimer/BheKorB_dimer_500samples-wPotentials-pdb-files/rank_457_model_464.pdb`,
the best DS1-interface member of the 1,000-model Tamarind/Boltz ensemble
(ipTM 0.499, 33 inter-chain contact pairs, 100% of interface residues in the
DS1 reference set taken from the tetramer model). Rigid-body reoriented onto
its principal axes to minimise box volume (90.0 x 35.2 x 79.2 A ->
83.4 x 59.9 x 33.5 A); coordinates otherwise untouched. Mean pLDDT 77.0.

Verified before building: 89 residues per chain, no missing heavy atoms.
Verified after building: the interface residue set is exactly
{1,2,3,6,7,9,10,13,14,16,17,20,21,24} on both chains — the DS1 set, 100%.

## Build

`build_ds1_dimer.tcl <condition> <KCl mM> <MgCl2 mM> <n_replicas> <padding A>`
runs psfgen -> solvate -> autoionize under VMD. As used:

    vmd -dispdev text -e build_ds1_dimer.tcl -args kcl50      50  0 8 12
    vmd -dispdev text -e build_ds1_dimer.tcl -args kcl50_mg10 50 10 8 12

Each condition is solvated ONCE, then autoionize is run once per replica with
a different seed (1000*r+7), so the eight replicas share identical water
coordinates and have INDEPENDENT ion placements. That is deliberate: Mg2+
does not exchange on MD timescales, so the ensemble over replicas is what
samples ion positions. Verified: ion coordinates differ between replicas.

Protonation: HSD at His39 and His52 (project convention, settled by PROPKA on
an equilibrated ensemble). Termini: NTER/CTER, i.e. the real 89-residue
protein — unlike the tetramer+DNA systems, which use neutral ACE/CT2 caps.
The N-terminus sits three residues from the D4/E5/E8 patch this experiment
measures, so its physical +1 is kept rather than capped away. Net charge is
+2 per protomer either way. To switch, set TERMINI at the top of the script.

Ion counts use n_ion = c[M] * n_water / 55.5, then chloride balances the
solute's +4.

## Systems as built

| condition    | atoms  | waters | K+ | Mg2+ | Cl- | nominal           | net charge |
|--------------|--------|--------|----|------|-----|-------------------|------------|
| kcl50        | 50,498 | 15,838 | 14 |  0   | 18  | 49.1 mM KCl       | 0.0000     |
| kcl50_mg10   | 50,480 | 15,838 | 14 |  3   | 24  | + 10.5 mM MgCl2   | 0.0000     |

Cell 108.870 x 84.452 x 58.863 A (12 A padding), PME 112 x 88 x 60.
Clash audit of rep1 of each: no protein-protein or protein-ion contact below
2.2 A; 118-119 water-water contacts at the periodic seam, which is normal for
a solvate-built box and is removed by the first minimisation.

### The honest limitation of the Mg2+ arm

10 mM MgCl2 in a 15,838-water box is THREE ions. Eight replicas x 3 ions x
20 ns of analysed trajectory is ~480 ion-ns, against roughly 40,000 ion-ns in
van der Valk's 1.1M-atom boxes. If P(Mg2+) at D4/E5/E8 comes back at zero,
that is a weak null, not a strong one. Options if more power is needed:
add replicas (the builder is deterministic — rerun with a larger n and
replicas 1-8 are reproduced byte-for-byte), or raise the MgCl2 concentration
and state it as a deliberate enrichment rather than a physiological value.

## Running

`run_ds1.sh <condition> <replica>` submits ONE job per replica that runs
`ds1_eq.inp` then `ds1_prod.inp` in sequence, aborting if equilibration fails.
This is preferred over the two-job `submit_all.sh` route because the dmpi
association allows only MaxSubmit=12 jobs per partition, so one job per
replica doubles how many replicas can be queued at once.

QUEUE DISCIPLINE: the association also allows only MaxJobs=2 running per
partition, shared with the tetramer+DNA production. The dimer jobs are
submitted with `scontrol update jobid=... nice=5000` so they sit strictly
below the tetramer chains in priority and only start when no tetramer job is
eligible. Keep doing this for later batches while the manuscript runs are
live.

Before submitting, make the CHARMM parameters reachable: the inputs reference
`../../toppar/`, i.e. a `toppar` directory in this package root. On Santos
Dumont: `ln -s /path/to/BheKorB/toppar toppar` here.

Equilibration: 20,000 steps minimisation then 0.5/1/1/1/0.5 ns at
k = 1.0/0.5/0.25/0.1/free — the same ladder shape as the tetramer systems.
Production: 30 ns per replica at 298.15 K, 100 ps frames, first 10 ns
discarded. MEASURED throughput on one V100 + 12 cores is 0.0040-0.0048 s/step,
i.e. 36-43 ns/day - not the ~70 ns/day a naive scaling from the 105k-atom
tetramer would predict, because GPU overheads do not halve with the box.
Equilibration (4 ns) plus production (30 ns) is therefore ~19 h per replica,
which fits one 36 h job: `run_ds1.sh <condition> <replica>` submits that
single combined job. Sixteen replicas is roughly 13 GPU-days in total.

## Toolchain note

Built locally with VMD 1.9.4a57 (psfgen 2.0, solvate 1.7, autoionize 1.5) and
the CHARMM36 protein topology bundled with that VMD
(`readcharmmtop1.2/top_all36_prot.rtf`), because Santos Dumont was unreachable
at build time. The cluster builds use VMD 1.9.3 and the toppar copy in the
project tree. Before production, diff the cluster's `toppar/top_all36_prot.rtf`
against the bundled one; the runtime force field comes from
`par_all36m_prot.prm` on the cluster either way.

## Where this lives

`/Users/karl/Documents/Desktop-items/UNIFESP/Projects/KorAB/BheKorB_DS1_dimer_noDNA/`

Sibling of `BheKorB_tetramer_w_DNA/` (the tetramer MD systems), matching the
project convention that MD systems get their own top-level folder. The solute
came from `BheKorB_dimer/BheKorB_dimer_500samples-wPotentials-pdb-files/`,
which stays where it is — this folder holds only the MD systems built from it.

Layout:

    README.md                  this file
    build_ds1_dimer.tcl        psfgen -> solvate -> autoionize (deterministic)
    ref.tcl                    writes restraints_graded.ref per replica
    run_namd.sh                SLURM submitter, with the NAMD_RC exit fix
    submit_all.sh              eq -> prod with afterok, all replicas
    model/                     oriented solute + per-chain psfgen inputs
    build_kcl50.log            full build log, condition 1
    build_kcl50_mg10.log       full build log, condition 2
    kcl50/                     dry.psf/pdb, solvated.psf/pdb, rep1..rep8/
    kcl50_mg10/                same

Each `repN/` contains `korb_ds1.psf`, `korb_ds1.pdb`,
`restraints_graded.ref`, `ds1_eq.inp`, `ds1_prod.inp` — everything needed to
run that replica, nothing shared except the toppar symlink you create.
