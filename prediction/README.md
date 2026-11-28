# Structure prediction

Co-folding inputs, the generators that produce them, the screens that read the
resulting ensembles, and the selection scripts that stage the models which become
MD systems. `ENSEMBLES.md` is the record of the ensembles themselves, which live
outside the repository.

Predictions were run with Boltz-2 through Tamarind, with Chai-1 as an independent
check on the relaxed tetramer and AlphaFold 3 as an independent check on the KorA
wedge. Ensembles are 100 to 500 models per arm.

## inputs/

Boltz-2 YAML. Restraints are `constraints` entries with `max_distance`, chosen so
that arms differ only in the hypothesis under test.

| File | Composition | Restraint design |
|---|---|---|
| `boltz_korab_dimer.yaml` | KorA2 + KorB2, 20 bp box | one DS1 interface, KorA dimer in that cleft |
| `boltz_korab_dimer_trw40.yaml` | KorA2 + KorB2, 40 bp *trw* island DNA | as above, on the real genomic operator with flanks |
| `boltz_korab_tetramer.yaml` | KorA4 + KorB4, two tandem boxes | DS1-DS2-DS1 with a KorA dimer under each DS1 cleft |
| `boltz_korab_tetramer_v0_allwedge.yaml` | KorA4 + KorB4, 80 bp genomic | 29 restraints: wedge on all four KorA protomers |
| `..._v1_noKorA.yaml` | same | 13 restraints: KorB DS1/DS2 only, KorA free to dock anywhere |
| `..._v2_oneside.yaml` | same | 23 restraints: wedge on one protomer per KorA dimer |
| `..._v3_bothsides.yaml` | same | 29 restraints: v2 plus far-face restraints on the free protomers |
| `boltz_korab_tet_relaxed60.yaml` | KorA4 + KorB4, 60 bp | 9 restraints, one per domain interface, max_distance 6.0 |
| `boltz_korab_tet_straddle60.yaml` | same | as relaxed60, but each KorA dimer paired across rod positions i and i+2 |
| `boltz_korab_tet_strfree60.yaml` | same | straddle with the two terminal cleft restraints dropped |
| `boltz_korab_hexamer.yaml` | KorA6 + KorB6, 60 bp | three tandem consensus boxes |
| `boltz_korab_hexamer_100bp.yaml` | KorA6 + KorB6, 100 bp | three native operators, each with genuine genomic flanks |
| `boltz_korab_hex_alt100.yaml` | KorB6 + KorA4, 100 bp | DS2-DS1-DS2-DS1-DS2 alternation enforced, two KorA dimers bridging to the new ends |
| `korb_ds1_dimer_boltz.yaml` | KorB2, no DNA | constraints taken from the DS1 interface of the tetramer and verified over MD frames. Without them, isolated KorB 1-47 folds to DS2 in 5 of 5 samples |

`bhe_genome.fa` is the *B. henselae* Houston-1 sequence the genomic-DNA builders
slice. The operator used throughout is `BX897699.1:1812137-1812176`.

## builders/

Each builder derives variant YAML from a parent so that only the restraints under
test differ. `make_tamarind_batch.py` turns one YAML into N independent jobs,
which is how model counts above 5 are obtained: the sample count is a
command-line flag of `boltz predict`, not a YAML field. `constraint_table.py`
prints the restraint table used in the methods. `chai_cif_to_pdb.py` converts
Chai-1 output to the Boltz chain convention so one set of screens reads both.

## screening/

One CSV row per model. The architecture call lives in `rod_screen.py`, which
examines every KorB chain pair and accepts a rod only when there are exactly
three oligomerisation interfaces forming an open path; `check_ensemble.py` is
retained for its confidence, hook-engagement and curvature columns but its own
topology call only looked at consecutive chain IDs and reported ring-closed
assemblies as canonical rods.

Grouped by question:

- **Architecture**: `rod_screen.py`, `classify_architecture.py`,
  `diagnose_topology.py`, `surface_availability.py`, `export_rings.py` (in
  `selection/`), `rmsd_to_model56.py`.
- **DNA engagement**: `dna_footprint.py`, `rgr_projection.py`,
  `minor_groove.py`, `hook_divergence.py`, `angle_vs_curvature.py`.
- **KorA placement**: `kora_groove_screen.py`, `kora_pairing.py`,
  `bridge_test.py`, `ds2_unit_test.py`, `kab_nodna.py`, `kab_pocket.py`.
- **Which KorA-KorB interface is real**: `dbd_orientation.py`, `dbd_facemap.py`,
  `dbd_kora_interface.py`, `dbd_kora_pairs_dna.py`, `linker_pairs_dna.py`,
  `validate_newface.py`, `validate_farface.py`, `farface_architecture.py`.
- **Geometry quality**: `clash_triage.py`, `ds1_clash_detail.py`,
  `kink_helix1.py`, `buckle_scan.py`, `buckle_check.py`.
- **Cross-predictor checks**: `af3_census.py`, `af3_cleft.py`,
  `af3_korb_iface.py`, `compare_relaxed.py` (Chai-1 against Boltz-2).
- **Arm comparison**: `compare_arms.py`, `analyse_straddle.py`,
  `screen_straddle.py`, `screen_probe.py`, `screen_boltz3.py`,
  `final_selection.py`.

`final_selection.py` is the combined filter: a genuine linear DS1-DS2-DS1 rod,
both KorA dimers reading the major groove through their reading face, all four
AT-hooks within 4.5 A of a minor-groove acceptor, then graded by clash content
into clash-free and side-chain-only tiers.

## selection/

Stages chosen models as PDB files with a summary table that justifies the choice.
`ds1_donor_screen.py` is the pattern for picking a model that will become an MD
system: confidence alone picked a model whose KorA backbone drives into the DNA
phosphates, so candidates are superposed onto the duplex donor exactly as in the
composite build and scored on fit RMSD, closest approach and hard clashes before
ranking.

Outputs land in `../results/prediction/`.
