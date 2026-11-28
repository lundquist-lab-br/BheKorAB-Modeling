# Conventions and metric definitions

Conventions that scripts in this repository assume, and metric definitions that
were corrected at least once during the work. Reading this before writing a new
analysis saves repeating a mistake.

## Sequences

```
KorB (89 aa)  MNLDELQEMRIQIDAELKKRQAKEKQNARRKILEIANAHGIDIADLVRKERHYRNPNNQWELWNGRGRKPKWIKEWLENGYALEELEVT
KorA (97 aa)  MIEQNSVDIAFNQKAAREITVVMRSEREWYFTFVADDPITGKPNEYTLLTQRGKLRTWADPKYLFKFLHERGVTYGKFNLNQDKKNETIQYASSNSS
```

Scripts that handle several assembly sizes infer chain roles from polymer length
(89 = KorB, 97 = KorA, nucleotides = DNA) rather than from chain letters, so the
same code runs on dimer, tetramer and hexamer models.

## Residue ranges

| Range | Region |
|---|---|
| KorB 1-24 | DS1, the N-terminal self-complementary oligomerisation surface |
| KorB 25-48 | DS2, the C-terminal oligomerisation surface |
| KorB 2-36 | the oligomerisation helix proper. Residues 37 and beyond are not helical in any run of this project, so i to i+4 distances there are large by construction and must never be read as breaks |
| KorB 49-60 | linker |
| KorB 61-89 | DNA-binding domain; 62-89 when measuring domain rigidity |
| KorB 66-68 | the Arg-Gly-Arg AT-hook; the core motif is R66-G67-R68-K69-P70 |
| KorB 1-40 | the dimerisation region used for the H-NS open/closed observable. Using 1-49 instead gives spurious contact fractions, because residue 49 and residue 62 are only a 12-residue linker apart and are always within 6 A |
| KorA 4, 27, 50, 51, 52, 56, 58, 59, 60, 63 | the major-groove reading face, Arg52 and Tyr63 dominant |

## Chains and segments

- Tetramer systems: `PROA` to `PROD` are KorB, `DNAA` and `DNAB` the two strands.
  In the rod labelled A-B-C-D the inner pair B-C is joined by DS1 and the outer
  protomers attach through DS2 (A-B and C-D).
- Quad systems: `PROA` and `PROB` are KorB, `PROC` and `PROD` KorA, `DNAA` and
  `DNAB` the 20 bp box, plus `segid ION`.
- Prediction ensembles with both proteins: chains A-D KorB, E-H KorA, I/J DNA;
  KorA dimers are E-F and G-H.
- Hexamer builds letter the KorB chains in rod order, so alphabetical order is
  path order, and the DNA strands are M (top) and N (bottom).

Do not hard-code which chain pair is DS1. A relabelling in November 2026 made a
previously correct constant wrong. `analysis/vmd/korb_inspect.tcl` determines it
from the loaded coordinates: it counts heavy-atom contacts under 5 A for all six
chain pairs, keeps pairs with more than 50 contacts, and calls the pair whose
median contacting residue number is below 24 the DS1 interface.

## Time axes of the strided trajectories

VMD drops the DCD timing header when it writes a strided file, so frame times are
reconstructed, not read:

| Trajectory | Spacing | Frame time |
|---|---|---|
| Tetramer production, strided by 5 | 0.5 ns | `t = 0.1 + 0.5*i` |
| DS1 dimer production, strided by 2 | 0.2 ns | `t = 0.1 + 0.2*i` |
| KorA dimer production, step 1 | 0.1 ns | `t = 0.1 + 0.1*i` |
| KorA dimer equilibration, step 10 | 0.1 ns | `t = 0.01 + 0.1*i` |
| Quad systems | 0.2 ns | |

Production runs were restarted, so a chunk boundary can break uniform spacing.
`analysis/trajectory/times.py` holds the per-chunk `(nset, istart, nsavc)` triples
read from the original NAMD headers and is the authority for the DS1 dimer axis.

Strided copies are inspection resolution. They will catch a persistent helix
break but can miss a sub-nanosecond transient; pull the full 100 ps DCD for any
transient-level question.

## Metric definitions that were corrected

**AT-hook engagement.** The RGR motif reads the minor groove, so counting
contacts to phosphate O1P/O2P returns about zero and is misleading. The
acceptors are purine N3 (ADE, GUA) and pyrimidine O2 (CYT, THY). It is Arg68,
not Arg66, that inserts into the groove, in both predicted arrangements and from
the as-built structure onward; Arg66 starts peripheral and drifts further out.

**RMSD of a multi-domain assembly.** A global CA fit gives about 9 A because the
four DNA-binding domains are mobile. Compute per group, each superposed on
itself: individual domains stay at 0.6 to 1.6 A while the oligomerisation core
reaches 6.5 to 6.8 A and the DNA phosphates about 8 A. The domains hold and the
assembly flexes.

**Periodic images.** NAMD wraps molecules into the cell, so a chain can jump to
the far side mid-trajectory and a plain distance then reports a false
dissociation. Always pass `box=ts.dimensions` to MDAnalysis distance functions.
In one KorA replica this made the dimer look like it broke at 85 ns; with
minimum-image distances the interface is intact to 150 ns.

**Helix breaks.** Scan every i to i+4 backbone hydrogen bond across residues 2 to
36 in all chains rather than only the site of interest, and separate signal from
background by time course: a real event is flat and then steps up and persists,
while an inherited equilibration distortion decays monotonically toward about
3.1 A. Fraying at the free N-termini of protomers not engaged in DS1 is
background present in every arm. The buckle marker is the pair O(20)-N(24) and
O(21)-N(25): 2.77 and 3.00 A intact, 6.02 and 6.07 A fully buckled, bend 17.3 to
47.1 degrees.

**Bend direction of a helix.** A raw CA sits about 2.3 A off the helix axis and
precesses every 3.6 residues, so a direction taken from raw CA positions is
dominated by helical phase. Smooth each axis point over CA i-2 to i+2.

**Ion concentration near DNA.** A box-average concentration is meaningless for a
system containing a polyelectrolyte. Compare the bulk value beyond about 25 A
from the DNA. Co-ion exclusion, Cl- near zero at contact and rising to bulk, is
the diagnostic that a real counterion atmosphere has formed, not just cation
enrichment. "Bound" is the wrong criterion for a monovalent counterion: K+
screens by maintaining a time-averaged excess through rapid exchange, and in the
tetramer box a third of the K+ never contact a phosphate at all while 81% of the
DNA charge is neutralised within 9 A.

**Protein charge contributions.** Count charged residues once each, at a
representative atom (Arg CZ, Lys NZ, His CE1, Asp CG, Glu CD). Selecting Arg
NE/NH1/NH2 triples the count and inflates the screening fraction past 100%.

**extraBonds files.** NAMD uses 0-based atom indices. Reading them as 1-based
makes correctly specified restraints look catastrophic. Validate by computing the
restrained distances in the starting structure under both conventions and keeping
the one that reproduces the stated r0.

**Protonation.** Single-structure PROPKA is not a reliable guide for a group near
the pH of interest; it can be off by a full unit against the MD ensemble. Sample
about 10 frames from a trajectory that has actually run and report the fraction
of chain-frames above that pH.

## Analysis discard windows

Discard the first 10 ns of production for anything that depends on the ion
atmosphere (minor-groove occupancy, groove width, condensed-layer composition).
At the measured exchange rate K+ needs several nanoseconds to sample its
distribution, and the convention also matches the 10 ns discard of the study
being extended.
