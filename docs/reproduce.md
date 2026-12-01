# Reproducing the chain end to end

The pipeline runs in five stages. Stages 1 and 2 need a co-folding model and a
few CPU hours; stage 3 needs VMD; stage 4 needs GPUs and weeks of wall time;
stage 5 needs only this repository, because the tables that the figures consume
are included.

```
1 predict ──► 2 screen and select ──► 3 build ──► 4 simulate ──► 5 analyse and draw
  prediction/     prediction/           md/*/build   md/*/namd     analysis/, figures/
  inputs          screening, selection
```

## 1. Prediction

`prediction/inputs/` holds the Boltz-2 YAML for every arm that was run.
Restraint sets are expressed as `constraints` with `max_distance`, and the YAML
for the multi-arm experiments is generated rather than hand-edited: the builders
in `prediction/builders/` take one YAML and emit its variants, which is what
guarantees that arms differ only in the restraints under test.

```bash
cd prediction/builders
python build_tetramer_variants.py    # v0_allwedge, v1_noKorA, v2_oneside, v3_bothsides
python build_relaxed.py              # relaxed 9-restraint tetramer on 60 bp
python build_straddle.py             # as relaxed60, cleft restraints paired i -> i+2
python build_freeterm.py             # straddle with the terminal cleft restraints dropped
python build_hexamer_100bp.py        # three native operators with genomic flanks
python build_hexamer_alt.py          # DS2-DS1-DS2-DS1-DS2 hexamer with two KorA dimers
python build_hexamer_v2.py           # the alternating hexamer with 12 restraints added
python build_hex_variants.py         # v2 minus the V47 pairs, and minus them with groove pins
python build_tet42.py                # the v2 restraint scheme carried onto a 4+2 tetramer
```

The later builders take the YAML of the arm they extend as their argument, so a
variant is always the previous input plus or minus a named restraint set rather
than a fresh file. `build_hex_variants.py` exists because hexamer v2 changed
three things at once, duplex length, the KorA-DBD restraints and the KorA
I9-KorB V47 pairs, and only a variant that changes V47 alone can attribute the
tighter curvature to it. Seed and sample bookkeeping for the later arms is in
`settings_strfree_seeds.json`, `settings_hexalt_seeds.json` and
`settings_hexv2.json`.

Builders that insert genomic DNA read `prediction/inputs/bhe_genome.fa`. The
operator used throughout is the *trw* island site `BX897699.1:1812137-1812176`,
a 20 bp box `ATCAAAATTGAAATAATGAT` with 10 bp of real genomic flank each side.

Boltz-2 was run through Tamarind. Note that `numSamples` is not part of the Boltz
YAML schema: the sample count is the command-line flag `--diffusion_samples`,
fixed at 5 per job in that interface, so N models means N/5 independent jobs each
drawing its own seed. `prediction/builders/make_tamarind_batch.py` builds that
batch input, and `submit_variants.sh` shows the upload and submit sequence.
Chai-1 outputs are converted to the Boltz chain convention by
`chai_cif_to_pdb.py` so the same screening code reads both.

`constraint_table.py` prints the restraint table for the dimer, tetramer and
hexamer inputs, which is what the methods section quotes.

## 2. Screening and selection

Screening scripts read a directory of `result_model_*.pdb` and write one CSV row
per model. The entry points:

| Script | Question |
|---|---|
| `check_ensemble.py` | per-model confidence, AT-hook engagement, DNA curvature, clashes |
| `rod_screen.py` | is the KorB tetramer a genuine open DS1-DS2-DS1 rod? Examines every chain pair, not only consecutive ones |
| `classify_architecture.py` | open rod, closed ring or branched, with weak interfaces reported separately |
| `kora_groove_screen.py` | does each KorA dimer read the major groove through its reading face? |
| `kora_pairing.py` | does a KorA dimer sit within one DS1 pair (cis) or span the central DS2 junction (straddle)? |
| `final_selection.py` | the combined filter: linear rod, both KorA dimers reading the major groove, all four AT-hooks in the minor groove, then graded by clash content |
| `clash_triage.py` | are the sub-2.0 A contacts peripheral (relaxable by restrained minimisation) or backbone and motif (not) |
| `hook_geom.py` | the current screen: clashes weighted by region (2.2 A over the hook, 2.0 A elsewhere) and an under-the-backbone test on every hook |
| `strict_screen.py` | insertion redefined as a guanidinium nitrogen within 3.5 A of a minor-groove acceptor, with every non-bonded pair below 2.0 A counted as a clash |
| `screen_dec1.py` | one pass over several arms at once, with the rod topology each was built to produce read from its restraint list |
| `bp_integrity.py` | is the duplex still Watson-Crick paired, pair by pair |
| `selfapproach.py` | does the duplex fold back on itself while staying fully paired |
| `hook_spacing.py` | how far apart along the duplex are the hooks of protomers adjacent on the rod |
| `curv_models.py` | radius of curvature of each model's duplex, comparable with the MD measure |
| `ds_state.py` | does a KorB pair join through DS1 or DS2, with mixed contacts reported separately |
| `kab_interface.py`, `kab_compare.py` | the KorA-to-KorB-DBD interface, DBD-only reference against full-length |

Three criteria were tightened during the work, and the later scripts are the
ones to use. `hook_geom.py` replaces an unweighted clash count, because an
overlap on the oligomerisation surface does not matter in the way one in the
AT-hook does. `strict_screen.py` replaces the 4.5 A any-atom insertion test,
which a backbone atom can satisfy while the arginine points away. And a model
can pass every hook and clash test with a duplex that has frayed or folded back,
which is what `bp_integrity.py` and `selfapproach.py` catch; the hexamer
re-export applies both.

`rod_screen.py` supersedes the topology call in `check_ensemble.py`, which only
examined consecutive chain IDs and therefore reported ring-closed assemblies as
canonical rods. Use `rod_screen.py` for any architecture claim.

Selection scripts in `prediction/selection/` stage the chosen models as PDB files
and write the summary table that justifies the choice. `prediction/selection/sets/` holds the result of each
selection: the manifest with the full metric row for every exported model, and
the top-ranked model itself. `ds1_donor_screen.py` is
the pattern to follow when a model will become an MD system: rank by confidence,
then check that the chosen model actually places onto the duplex without driving
backbone into backbone, because the most confident model is not always the best
placer.

## 3. System construction

Each system directory under `md/` holds `build/` (psfgen, solvate, autoionize),
`namd/` (equilibration and production inputs) and `input/` (the starting
coordinates). Builds run headless:

```bash
vmd -dispdev text -e build2_straddle.tcl
vmd -dispdev text -e build_ds1_dimer.tcl -args kcl50 50 0 8 12
```

Before running any build, put the CHARMM36m topology and parameter files in a
`toppar/` directory the script can reach; the scripts reference `../toppar/` or
`../../toppar/` relative to the run directory.

Points that the build scripts encode and that are easy to get wrong:

- `top_all36_na.rtf` defines only ribonucleotides, so DNA needs `first 5TER last
  3TER` plus `patch DEO5 <seg>:1` and `patch DEOX <seg>:2..N`, then `regenerate
  angles dihedrals`. Rename DA/DC/DG/DT to ADE/CYT/GUA/THY, OP1/OP2 to O1P/O2P,
  C7 to C5M and ILE CD1 to CD.
- Solvate about 3% oversize so the NPT cell contracts onto the target volume.
- Before reusing a NAMD restart as build input, check the solute is not split
  across the periodic boundary and recentre it, because `solvate -minmax` is
  origin-centred.
- VMD's solvate and autoionize plugins emit roughly 31 psfgen parse ERROR lines
  while reading the water and ion topology. This is benign plugin noise, identical
  across builds that produce verified-correct systems. Judge the build by the
  final atom count, the net charge and NAMD's startup report.

`md/korb-tetramer-dna/input/cis_chains/` and `straddle_chains/` are the per-chain
psfgen inputs: heavy atoms only, caps stripped, 759 atoms per KorB chain. The cis
set was extracted from the built system for this repository, so the second half
of `build_cis_hsd.tcl` (from `resetpsf` onward) reproduces that system without
the cluster restart file its first half reads.

## 4. Simulation

NAMD inputs carry the full protocol, including the restraint ladder, in their
header comments. One equilibration and one production input per system is
included; replicas differ only in `outputName`, the velocity seed and, where the
design calls for it, the ion placement seed. `md/cluster/make_replicas.sh` shows
the substitution, and the seeds actually used are in
[systems.md](systems.md).

`md/cluster/` also holds the job management used on Santos Dumont:
`run_namd.sh` for single submissions, and `run_queue.sh` with `node_agent.sh`
for the pattern that keeps every GPU of a node busy by pulling tasks from a
plain-text queue file, which can be edited while the job runs. `sdstatus.sh`
reports queue state with NAMD progress parsed from the logs.

A multi-phase restraint ladder does not need one job per phase: NAMD cannot
change `consref` between `run` blocks but it can change `constraintScaling`, so
one input with repeated scaling and run blocks does the whole ladder in a single
submission. That is why the graded reference writes two tiers into the B column
of one file (backbone 1.0, other solute heavy atoms 0.2) rather than using two
reference files.

## 5. Analysis and figures

Analysis reads strided trajectories from `$KORAB_DATA`. Set it to the directory
holding `BheKorB_tetramer_w_DNA/`, `BheKorB_DS1_dimer_noDNA/`,
`KorA_dimer_DNA_b250/` and `korab_quad/`.

```bash
export KORAB_DATA=/path/to/KorAB
cd analysis/trajectory
python an_tet.py     # tetramer time series: bend angles, H-bonds, interface contacts
python an_ds1.py     # DS1 dimer time series and ion occupancy
python curv_md_kora.py        # duplex curvature, KorA dimer replicas
python curv_md_tetramer.py    # duplex curvature, both tetramer architectures
python md_arg_engagement.py   # Arg66 and Arg68 distances to groove and phosphate
python core_pair_persistence.py   # occupancy of the conserved core pairs
```

The two curvature scripts import `curv_compare.median_radius` from
`prediction/screening/`, which is the point of them: prediction and trajectory
are measured by the same function over the same 20 bp span, so the numbers in
`results/prediction/curv_models.csv` and `results/md/curv_md*.csv` can be put on
one axis. `figures/panels/fig_dna_curvature.py` does exactly that.

These two regenerate the inputs that the panel scripts read. Regenerating them
matters: the saved copies of `pooled21.npz`, `hbond21.npz` and the retention
tables correspond to the final 160 ns window, and a figure rebuilt against an
older copy will differ in the heatmap panels even when the time-series panels are
identical.

Figures then draw from `results/md/`:

```bash
cd figures/panels
python figY_counts.py     # Figure C, oligomerisation interfaces
python figD_relabel.py    # Figure E, conserved hydrophobic core pairs
python figW_relabel.py    # Figure F, tetramer helix bending
python figF_v4.py         # Figure G, DS1 dimer bending
python figG_v4.py         # Figure H, ion occupancy
python figD_main.py       # the two-panel main-text version of Figure D
python fig_dna_curvature.py   # curvature of simulations beside predictions
```

Figures A and B are three-stage: geometry, then a VMD/Tachyon render, then a
matplotlib composition. See `figures/README.md`; they need `$KORAB_VMD` pointing
at a VMD installation and the pre-rendered panels in this repository let you
rerun only the composition step.

Every matplotlib figure is also written as SVG with `svg.fonttype = none`, so
each label stays a live text object for hand placement in Illustrator or
Inkscape. Once a figure has been hand-edited, that SVG is the master; do not
regenerate it from the script afterwards.
