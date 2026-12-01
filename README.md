# BheKorAB-Modeling

Structure prediction, molecular dynamics and analysis for the *Bartonella henselae*
KorA/KorB plasmid-maintenance regulators, modelled as H-NS-like xenogeneic
silencers.

The repository holds the code and the derived numbers for the whole chain:
co-folding predictions of KorB and KorA assemblies on operator DNA, selection of
the models that become simulation systems, CHARMM36m system construction, NAMD
equilibration and production, trajectory analysis, and the scripts that draw the
manuscript figures. Trajectories and solvated systems are too large to ship; what
is here is everything needed to rebuild them and everything needed to redraw the
figures from the tables that are included.

## The proteins

KorB is 89 residues: an N-terminal oligomerisation region carrying two distinct
self-association surfaces (DS1, residues 1 to 24, and DS2, residues 25 to 48), a
linker (49 to 60), and a DNA-binding domain (61 to 89) whose Arg66-Gly67-Arg68
AT-hook motif reads the DNA minor groove. KorA is 97 residues and reads the
*kor* box major groove through Gln4, Arg27, Thr50, Gln51, Arg52, Arg56, Trp58,
Ala59, Asp60 and Tyr63.

Alternating DS1 and DS2 interfaces build a KorB rod along the duplex; KorA dimers
dock into the cleft formed at each DS1 pair. The modelling asks which of those
arrangements survives dynamics.

## Layout

| Directory | Contents |
|---|---|
| `prediction/` | Boltz-2 and Chai-1 inputs, the scripts that generate them, ensemble screening, and model selection with the manifest and top model of each selected set under `selection/sets/` |
| `md/` | CHARMM36m system builds, NAMD inputs, starting structures, cluster job management |
| `analysis/` | Trajectory analysis that produces the tables in `results/`, plus the VMD inspection toolkit |
| `figures/` | Generators for manuscript Figures A to H, and the final images |
| `results/` | Derived tables: the output of the analysis and screening scripts, plus the two allocation cost models under `planning/` |
| `docs/` | Systems table, naming and metric conventions, end-to-end reproduction notes, and what was deliberately left out |

Start with [docs/reproduce.md](docs/reproduce.md) to run the chain, or
[docs/systems.md](docs/systems.md) for what each simulated system is.

## Simulated systems, in brief

Six arms, all CHARMM36m, NAMD 3.0.1, 150 mM KCl unless stated, His39 and His52
neutral (HSD), no Mg2+ except where it is the variable under test.

1. **KorB tetramer on 40 bp DNA, same-face** (DNA-binding domains on one face of
   the duplex), 3 replicas.
2. **KorB tetramer on 40 bp DNA, alternating-face** (domains straddling the
   duplex), 3 replicas. The same-face and alternating-face systems differ only in
   the predicted starting arrangement and are the central comparison.
3. **KorB DS1 dimer, DNA-free**, 50 mM KCl with and without 10 mM MgCl2. Tests
   whether Mg2+ occupies the D4/E5/E8 patch that aligns to the H-NS Mg2+ site.
4. **KorA dimer on the 20 bp *kor* box**, 3 replicas of 150 ns.
5. **KorA2:KorB2 quad**, a 2x2 design crossing the KorB-KorB join (DS1 or DS2)
   with the presence of the duplex.
6. **KorA2:KorB2 on the 40 bp *trw* operator**, both proteins together on the
   operator in its native genomic context, three replicas queued 30 November
   2026 and still running.

## Software

| Tool | Used for |
|---|---|
| Boltz-2 (run through Tamarind), Chai-1, AlphaFold 3 | co-folding predictions |
| VMD 1.9.3 / 1.9.4 with psfgen, solvate, autoionize | system construction, trajectory inspection, Figure A and B renders |
| NAMD 3.0.1 (multicore-cuda or multicore-avx512) | equilibration and production |
| Python 3.11 with MDAnalysis, NumPy, SciPy, pandas, matplotlib, Pillow | analysis and figures |
| PROPKA 3.5.1 | protonation states on equilibrated ensembles |
| Prodigy | interface binding energies |
| STRIDE (bundled with VMD) | secondary structure for the protomer figure |

CHARMM36m parameter files are not redistributed here. Obtain `top_all36_prot.rtf`,
`top_all36_na.rtf`, `par_all36m_prot.prm`, `par_all36_na.prm`,
`par_water_ions_namd.prm` and `toppar_water_ions.str` from the MacKerell
distribution and place them in a `toppar/` directory that the build scripts and
NAMD inputs can reach.

## Configuring paths

Analysis and figure scripts read trajectories from a project data directory and,
for the structural figures, call VMD. Both are environment variables with a
fallback, so nothing needs editing:

```bash
export KORAB_DATA=/path/to/KorAB          # holds BheKorB_tetramer_w_DNA/, KorA_dimer_DNA_b250/, korab_quad/, ...
export KORAB_VMD=/Applications/VMD.app/Contents/vmd   # directory holding vmd, tachyon and stride binaries
export KORAB_RESULTS=/path/to/this/repo/results/md    # optional; defaults to the copy in this repository
```

Build scripts and NAMD inputs keep the cluster paths they were run with, because
they are a record of what was executed. Adjust them to your filesystem before
rerunning; see [docs/reproduce.md](docs/reproduce.md).

## Data not in this repository

Trajectories (DCD), solvated systems (PSF and solvated PDB), restart files and
the full prediction ensembles (several thousand models, about 2 GB) are too large
for Git. The repository ships the starting structures each system was built from,
the build scripts that turn them into solvated systems, and the tables the
analysis produced, so every figure can be redrawn without them and every system
can be rebuilt from scratch.

## Status

The work is unpublished. Figure letters A to H are placeholders assigned by order
of first mention; final numbering is set at submission.

## Licence

Code is released under the MIT Licence (see `LICENSE`). The derived tables and
figures are part of an unpublished manuscript; please contact the authors before
reusing them.
