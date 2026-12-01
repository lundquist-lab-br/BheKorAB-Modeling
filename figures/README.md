# Figures

Figure letters are placeholders assigned by order of first mention in the text;
final numbering is set at submission. Each figure has exactly one current
generator.

| Figure | Content | Generator | Main inputs |
|---|---|---|---|
| A | Tetramer on DNA, with interface and AT-hook insets | `figA_tetramer/`: `geom.py` then `render.py` then `compose.py` | `input/korb_cis_eq_end.pdb` |
| B | KorB protomer domains beside the H-NS AlphaFold model | `figB_protomer/`: `geom_p.py` then `render_p2.py` then `compose_p.py` | `input/korb_protomer.pdb`, `input/hns_af.pdb` |
| C | Oligomerisation interfaces: per-residue occupancy maps and contact counts | `panels/figY_counts.py` | `korb_interface_contact_counts.csv`, `korb_interface_retention.csv`, `pooled21.npz` |
| D | DNA engagement by the AT-hook | `panels/figX_relabel.py` | trajectories, plus `panels/input/footprint_panel.png` and `korb_fig1_rgr_stability.png` |
| E | Conserved hydrophobic core pairs of the two interfaces | `panels/figD_relabel.py` | `korb_core_pair_distances.csv` |
| F | Tetramer helix bending, six replicas by four protomers | `panels/figW_relabel.py` | `korb_buckle_timeseries.csv`, `hbond21.npz` |
| G | DS1 dimer bending, six replicas | `panels/figF_v4.py` | `korb_ds1_bend_timeseries.csv`, `ds1_hbond21.npz` |
| H | Ion occupancy along the DS1 dimer sequence | `panels/figG_v4.py` | `korb_ds1_ion_occupancy.csv`, `korb_ds1_ion_concentration.csv` |

Two further images are in `final/` without being lettered figures of the draft:

| Image | Content | Generator | Main inputs |
|---|---|---|---|
| `FigD_main_dna_engagement.png` | the two-panel main-text cut of Figure D: engagement time course over the top-down view | `panels/figD_main.py` | trajectories, plus `figD_panelB.png` |
| `dna_curvature.png` | radius of curvature over 20 bp, the three MD arms beside the tetramer and hexamer predictions | `panels/fig_dna_curvature.py` | `curv_md.csv`, `curv_md_tetramer.csv`, `curv_models.csv` |

`FigD_main_dna_engagement.png` and `FigD_dna_engagement.png` are both current:
the first is the shorter main-text composition, the second the fuller version
with the later top-down panel. Which one the draft carries is a text decision,
not a figure one.

`figF_panelB/` and `figG_panelB/` hold the VMD states behind panel B of Figures F
and G, one `.vmd` and its pre-rotated `.pdb` per panel. Loading a state gives the
exact camera and representations of the published panel, which is how to adjust
one without rebuilding the composition geometry.

Every image in `final/` is byte-identical to the copy embedded in the manuscript
figure document (`KorB_modelling_figures.docx`, version 15 of 28 November 2026),
which is the test of currency applied here: a standalone render can be later than
the document and still not be the figure the paper carries. One is, Figure C,
where a render made at 19:39 on 28 November differs from the document's copy
across the contact-map panels; the document's copy is the one kept.

Scripts keep the names they were developed under; the table above is the
authoritative mapping. Figures G and H use the six final replicas, three per
condition, without periodic-image marks. Earlier generators that produce the
eight-replica version are not in this repository, and falling back to them is the
one mistake this set has made twice.

Inputs come from `../results/md/`, which `KORAB_RESULTS` can override.
`panels/style.py` holds the shared matplotlib style and is imported, not run.

## Structural figures

Figures A and B run in three stages, because the structure itself is drawn by
VMD and Tachyon while labels, insets and panel layout are matplotlib:

1. **Geometry** (`geom.py`, `geom_p.py`): chooses cameras, panel regions and
   label anchors, and writes `geom.json` / `map_p.json`.
2. **Render** (`render.py`, `render_p2.py`): drives VMD to write a Tachyon scene
   per panel and renders it to PNG. Needs `$KORAB_VMD` pointing at a directory
   holding the `vmd`, `tachyon` and `stride` binaries.
3. **Compose** (`compose.py`, `compose_p.py`): assembles panels, draws leader
   lines and places labels.

The rendered panels are included (`figA_tetramer/panels/`,
`figB_protomer/panels/`), so stage 3 can be rerun without VMD. The Tachyon scene
files are not: they are about 110 MB and `render.py` regenerates them.

Panel cameras can be set by hand instead of by the geometry stage.
`figA_tetramer/state_export.py` writes one VMD visualisation state per panel by
re-slicing the scene that `render.py` builds, so the states never drift from the
figure. Adjust a panel in the VMD GUI, do File, Save Visualization State, and
drop the result in `states_in/<panel>.vmd` for `render.py` to source;
`state_import.py` recovers the camera from it. The exported states are in
`figA_tetramer/states/`. A state must stay in Orthographic projection: labels are
placed by projecting atom coordinates onto the panel plane, which is only valid
for a parallel projection.

## SVG masters

Every matplotlib figure is written as both PNG and SVG with
`rcParams['svg.fonttype'] = 'none'`, so each label stays a live text object that
can be dragged in Illustrator or Inkscape. Three-dimensional renders stay
embedded bitmaps. Once a figure has been hand-edited, that SVG is the master for
it; regenerating from the script discards the hand placement. Figure D has no SVG
because it composes its final canvas in PIL.

Hand-placed label positions can be fed back: `figB_protomer/label_overrides.json`
holds positions parsed from an edited SVG, keyed by panel and label text, and
`compose_p.py` applies them and drops the leader for any label it finds there.

## final/

The current images as they appear in the manuscript, named by figure letter.
These are exported from the figure document, so they match what the document
shows rather than what a fresh run of the script would produce.
