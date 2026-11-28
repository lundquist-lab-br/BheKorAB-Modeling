# KorA / Boltz2 contents

Index written 25 Nov 2026. Two groups: complete job downloads in `raw_ensembles/`,
curated subsets in `selections/`. Counts exclude dotfiles.

## raw_ensembles

Full Tamarind downloads, nothing filtered. Folder names match the job names,
so a folder here can always be traced back with `tamarind status <job>`.

| folder | system | files | MB | note |
|---|---|---|---|---|
| `KorAB_tetramer_DNA_Seubert-pdb-files` | 4 KorB + 4 KorA + 40 bp, first submission | 12 | 7.1 | as downloaded |
| `KorAB_tetramer_DNA_Seubert-resubmit-pdb-files` | same system, resubmission 1 | 52 | 32.8 | as downloaded |
| `KorAB_tetramer_DNA_Seubert-resubmit-resubmit-pdb-files` | same system, resubmission 2 | 202 | 129.4 | as downloaded |
| `KorAB_tetramer_DNA_Seubert-resubmit-resubmit-resubmit-pdb-files` | same system, resubmission 3 | 202 | 129.4 | as downloaded |
| `KorAx2_DNA_Seubert-20bp-pdb-files` | KorA dimer + 20 bp kor box | 502 | 99.2 | as downloaded |
| `KorAx2_DNA_Seubert-20bp-pdb-files.zip` | archive of the **KorAx4** 20 bp job, misnamed; only copy of those models, not extracted | 1 | 26.1 | as downloaded |
| `KorAx2_KorBx2_DNA_Seubert-20bp-pdb-files` | KorA dimer + KorB dimer + 20 bp | 502 | 161.3 | as downloaded |
| `KorAx2_KorBx2_DNA_Seubert-40bp-pdb-files` | KorA dimer + KorB dimer + 40 bp | 502 | 194.6 | as downloaded |
| `KorAx2_KorBx2_no_DNA-pdb-files` | KorA dimer + KorB dimer, no DNA | 501 | 127.1 | as downloaded |
| `KorAx2_KorBx4_DNA_Seubert-40bp-pdb-files` | KorA dimer + 4 KorB + 40 bp | 202 | 103.0 | as downloaded |
| `korab_dimer_195` | KorAB dimer, 195 models, largest ensemble here | 1571 | 739.9 | as downloaded |
| `korab_hexamer_pilot_omo0m` | hexamer pilot | 59 | 149.7 | as downloaded |
| `metrics_KorAx2_KorBx2_no_DNA.csv` | metrics table for the no-DNA ensemble | 1 | 0.5 | as downloaded |

The zip is the one archive worth keeping: despite the `KorAx2` in its name it
contains the KorAx4 models, which exist nowhere else on disk. The other eight
zips were verified against their extracted folders and moved to the Trash on
25 Nov 2026.

## selections

Subsets produced by a screen. Most carry a `models_summary.csv` with the metrics
that earned each model its place, and filenames encode the key values.

| folder | what it is | files | MB | status |
|---|---|---|---|---|
| `hexamer_RGR_engaged` | hexamer models with all RGR motifs engaged | 22 | 20.2 | current |
| `korab_arriving_state` | composite arriving-state builds, 20 bp and 40 bp | 17 | 5.3 | current |
| `selected_21nov` | 21 Nov screen of the two 500-model KorA ensembles; has its own README | 65 | 17.8 | current |
| `selected_23nov` | 23 Nov screen, four sub-collections including the KorA-dimer-in-cleft set | 439 | 151.2 | current |
| `tetramer_closed_rings` | closed-ring topologies, kept deliberately as the counter-class to open rods | 12 | 7.8 | current |
| `tetramer_final_selection` | tier-1 picks combining straightness, major-groove readout and confidence | 24 | 17.6 | current |
| `tetramer_minorgroove_filtered` | models surviving the minor-groove filter | 10 | 7.0 | current |
| `tetramer_model56_like` | models resembling v0 model 56, ranked by worst clash | 13 | 9.3 | current |
| `tetramer_rod_valid` | tier A/B passes of the corrected architecture screen, across all tetramer arms | 50 | 36.7 | current |
| `tetramer_straddle60_tierA` | **newest.** 9 tier-A models from the straddle-restraint arms (25 Nov): open DS1-DS2-DS1 rod, all 4 rod positions engaged by KorA, 4/4 AT-hooks. `manifest.csv` carries the ranking | 10 | 6.4 | current |

### selections/superseded

| folder | what it is | files | MB | why superseded |
|---|---|---|---|---|
| `tetramer_relaxed60_best` | tier-1 picks of the relaxed60 (cis) arms | 34 | 23.3 | built on the buggy consecutive-chain topology call and a 4.0 A hook cutoff; use `tetramer_rod_valid` instead |

## naming note

Several 21-22 Nov job names use KorAx2 where the job actually contained four
KorA chains, and vice versa. Trust the chain count in the PDB over the folder name.

