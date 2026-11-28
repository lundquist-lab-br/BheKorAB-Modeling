# Trajectory analysis

Scripts read strided trajectories from `$KORAB_DATA` and write tables into
`../results/md/`. Metric definitions and the time-axis conventions they assume
are in [../docs/conventions.md](../docs/conventions.md); read that first, since
several of these measures were corrected at least once.

```bash
export KORAB_DATA=/path/to/KorAB
python an_tet.py
```

## trajectory/

**Entry points.** `an_tet.py` and `an_ds1.py` regenerate the full set of time
series behind the figures, for the tetramer and the DS1 dimer arms, at the final
analysis window. Run these after extending a trajectory; the saved `.npz` inputs
in `results/md/` correspond to the current window, and a figure rebuilt against
an older copy differs in the heatmap panels.

| Script | Measures |
|---|---|
| `an_tet.py` | tetramer time series: helix bend angle, backbone hydrogen bonds at the buckle site, interface contacts, per replica |
| `an_ds1.py` | DS1 dimer time series: bend, hydrogen bonds, ion occupancy and local concentration |
| `times.py` | exact frame times for the strided DS1 trajectories, reconstructed from the original NAMD DCD headers. Imported, not run |

**Interfaces.**
`contact_counts.py` (residue pairs in contact per frame),
`retention_fix.py` (retention referenced to the end of equilibration, as the
methods state), `iface_detail3.py` (per-residue occupancy maps),
`iface_sides.py` and `iface_span.py` (which face and how far along the helix an
interface runs), `bsa_segments.py` (buried surface area per segment),
`core_pairs.py` (conserved hydrophobic core pairs and the symmetry of equivalent
pairs across the two-fold), `interface_rmsd.py` (interface RMSD referenced to the
10 ns frame, which a frame-0 reference hides).

**Helix and domain geometry.**
`buckle_onset.py` (when the break forms and whether it persists),
`kink_in_md.py` (does the predicted helix-1 kink survive simulation),
`kink_direction.py` (bend direction on the smoothed helix axis, which removes
helical phase), `dbd_orient.py` and `dbd_roll.py` (DNA-binding domain
orientation), `protomer_ss.py` (secondary structure through STRIDE, used for the
protomer figure).

**DNA and ions.**
`rgr_stability.py` (AT-hook minimum distances and occupancy),
`ion_screening.py` (radial K+ and Cl- profile and neutralised fraction),
`per_residue_ions.py` (per-residue ion occupancy),
`kora_readout.py` (KorA base-pair contact footprint).

**Whole-system observables.**
`quad_observables.py` and `kora_dimer_observables.py` produce the per-frame
tables for the quad and KorA dimer arms, with minimum-image distances throughout.

**Utilities.**
`rewrap.py` makes fragments whole and moves every chain to the periodic image
nearest the largest chain, which is the prerequisite for any distance measured
without a box. `pbcheck.py` reports, for every frame, the minimum distance
between the solute and copies of itself under the 26 neighbouring lattice
vectors; compare it with the nonbonded cutoff to decide whether a box is large
enough.

## vmd/

| File | Role |
|---|---|
| `korb_inspect.tcl` | the inspection toolkit. Locates itself, works out which system it is sitting in, loads the strided trajectories and sets up representations. Procs: `korb_load`, `korb_wrap`, `korb_reps`, `korb_rmsd`, `korb_iface`, `korb_rgr`, `korb_helix`, `korb_ions`, `korb_all`, `korb_help` |
| `korb_reps.tcl` | startup preferences and the project's standard representations, intended to be sourced from `~/.vmdrc` |
| `vmdscripts.tcl` | a self-contained `align` proc: least-squares fit every frame onto a reference frame using protein CA, applying the transform to all atoms |
| `load_all_tetramer.tcl`, `load_all_ds1_dimer.tcl`, `load_all_kora_dimer.tcl` | load every replica of one arm as its own molecule, equilibration then production, each fitted on its own frame 0 |
| `pbc_frames.tcl` | draws the periodic cell for visual checks |

`korb_inspect.tcl` determines the DS1 interface from the loaded coordinates
rather than from chain names, so it is correct on both tetramer arrangements and
on systems built before the chains were relabelled. It also restricts its helix
scan to residues 2 to 36, because residues 37 and beyond are not helical in any
run of this project and would otherwise read as breaks.

These scripts take absolute paths where they source one another or point at a
trajectory directory. Adjust those lines to your filesystem; unlike the Python
analysis, they are not parameterised by environment variable.
