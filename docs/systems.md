# Simulated systems

Every system is CHARMM36m with TIP3P water, run in NAMD 3.0.1 at 1 bar with a
Langevin thermostat, 2 fs timestep, PME, and coordinates saved every 100 ps.
His39 and His52 are HSD throughout (settled by PROPKA on an equilibrated
ensemble, not on a static structure). Unless noted, DNA is neutralised with K+
and the bulk is 150 mM KCl with no Mg2+ and no extraBonds.

## 1. KorB tetramer on 40 bp DNA

Two arrangements of the same four protomers on the same duplex. This is the
central comparison of the MD work.

| | same-face ("cis") | alternating-face ("straddle") |
|---|---|---|
| Starting model | last frame of the preceding 10 ns K+ run, itself built from the original co-folded tetramer | Boltz-2 model `022_result_model_345` |
| Atoms | 104,527 | 105,183 |
| Waters | 31,867 | 32,085 |
| Ions | 160 K+, 90 Cl- | 161 K+, 91 Cl- |
| Cell, solvated to | 179.24 x 90.05 x 70.31 A | 168.5 x 83.5 x 80.5 A |
| Cell after NPT | 173.39 x 87.10 x 68.01 A | 163.48 x 81.01 x 78.10 A |
| PME grid | 200 x 100 x 80 | 192 x 96 x 90 |
| Equilibration | 20,000 min steps, then 0.5 ns at k=1.0, 2 ns at 0.5, 0.5 ns at 0.1 (3 ns) | 20,000 min steps, then 0.5 ns at 1.0, 1 ns at 0.5, 1 ns at 0.25, 1 ns at 0.1, 0.5 ns free (4 ns) |
| Restraint reference | heavy-atom, uniform | graded: backbone 1.0, other solute heavy atoms 0.2 |
| Replica seeds | 314159265, 271828183, 161803399 | 577215664, 141421356, 173205080 |
| Production | 3 x ~160 ns, first 10 ns discarded | 3 x 160 to 166 ns, first 10 ns discarded |

The solvation box is deliberately built about 3% oversize: VMD `solvate` leaves a
depleted shell, so a box built at the target volume contracts below it under NPT.
Both systems landed within 0.4% of the intended cell.

The same-face system starts from an already equilibrated solute, so its ladder
only has to relax a new ion atmosphere; the alternating-face system starts from a
fresh prediction and its graded ladder has to relax the solute itself. The graded
reference resolved all 12 sub-2.0 A clashes of the predicted model (all RGR,
Trp63 or Asn64 against phosphate) within the 20,000 minimisation steps.

Temperature 303.15 K. Build record: `md/korb-tetramer-dna/BUILD_RECORD.md`.

## 2. KorB DS1 dimer, DNA-free

The ionic-condition arm, built to ask whether Mg2+ occupies the D4/E5/E8 patch
when no duplex is competing for it.

| condition | atoms | waters | K+ | Mg2+ | Cl- | nominal |
|---|---|---|---|---|---|---|
| `kcl50` | 50,498 | 15,838 | 14 | 0 | 18 | 49.1 mM KCl |
| `kcl50_mg10` | 50,480 | 15,838 | 14 | 3 | 24 | + 10.5 mM MgCl2 |

Cell 108.870 x 84.452 x 58.863 A (12 A padding), PME 112 x 88 x 60, 298.15 K.
Solute is chains A and B of the best DS1-interface member of a 1,000-model Boltz
ensemble, rigid-body reoriented onto its principal axes. Termini are NTER/CTER
(charged), unlike the tetramer systems, because the N-terminus sits three
residues from the patch being measured.

Each condition is solvated once and then ionised once per replica with a
different seed, so replicas share water coordinates and have independent ion
placements. That is the design: Mg2+ does not exchange on MD timescales, so the
ensemble over replicas replaces exchange within a run. Equilibration is 20,000
min steps then 0.5/1/1/1/0.5 ns at k = 1.0/0.5/0.25/0.1/free.

Sixteen systems were built (8 replicas per condition). The manuscript figures use
six of them, three per condition, from the final build generation. The build
record `md/korb-ds1-dimer-nodna/BUILD_RECORD.md` states the honest limitation of
the Mg2+ arm: three Mg2+ ions per box is far less ion sampling than the study
being extended, so a null result there is a weak null.

## 3. KorA dimer on the 20 bp kor box

103,742 atoms, cubic cell 102.99 A, 33,045 waters, 90 K+ and 56 Cl- (150.5 mM),
net charge zero, 303.15 K. The cell is cubic deliberately: it removes any need
for an orientational restraint, so there are no colvars anywhere in this arm.

Solute is Boltz-2 model 250 of the `KorAx2_DNA_Seubert-20bp` ensemble, the
highest-confidence member. Three replicas share the relaxed solute and the
solvated box but have independent ion placement (autoionize seeds 20112026,
20112027, 20112028) and each runs its own equilibration ladder and production;
equilibration seeds 314159265 / 271828183 / 161803399 and production seeds
577215664 / 141421356 / 173205080.

Production is 150 ns per replica, unrestrained apart from Watson-Crick extraBonds
on the two terminal base pairs. Those are needed because the duplex is exactly
the 20 bp box with no flanking pairs, so a frayed terminus opens the binding site
itself; an earlier unrestrained run frayed from bp1 to bp2 in all three replicas
within 23 ns. That unrestrained run is retained as the matched control.

## 4. KorA2:KorB2 quad

A 2x2 design crossing the KorB-KorB join with the presence of the duplex, two
KorB and two KorA chains throughout, 150 mM KCl, cubic cells.

| system | join | DNA | atoms | cell (A) | production |
|---|---|---|---|---|---|
| `korab_arriving` | DS2 | 20 bp | 204,089 | 126.3 | 40.1 ns |
| `korab_nodna` | DS2 | none | 138,142 | 110.9 | 63.5 ns |
| `korab_ds1_dna` | DS1 | 20 bp | 204,200 | 126.3 | 40.1 ns |
| `korab_ds1_nodna` | DS1 | none | 158,565 | 116.0 | 53.2 ns |

The two DNA-containing systems are composites: a co-folded KorA2:KorB2 complex is
placed on the duplex by superposing its KorA dimer onto the KorA dimer of the
best KorA-plus-DNA model, and the DNA is carried across. The DS2 composite starts
with both KorB DNA-binding domains 17.3 A off the duplex and no contacts, which
is the point: it is a candidate arriving state, with KorA already reading the
major groove and KorB not yet engaged. The DS1 composite is the matched
counterpart, built by the same superposition from the same duplex donor.

Each ran 20,000 minimisation steps plus 3.5 ns of graded restraint release, then
production until the 24 h wall. All four have current restart files and are
continuable.

## Replica convention

All replicas start from the same equilibration restart with fresh
Maxwell-Boltzmann velocities and a distinct seed, so there is no rep1 asymmetry
to explain in the methods. The DS1 dimer and KorA dimer arms add a second,
independent source of variation: a separate ion placement per replica.

## Throughput, measured

On one V100 with 12 cores: tetramer boxes (about 105k atoms) 35.8 to 36.2 ns/day;
DS1 dimer (50k atoms) 36 to 43 ns/day, not the roughly 70 a naive scaling would
predict, because GPU overheads do not halve with the box; quad systems 44.2
(`korab_arriving`, `korab_ds1_dna`), 57.6 (`korab_ds1_nodna`) and 67.3
(`korab_nodna`) ns/day. A single CPU node (48 cores) runs the tetramer at 11.0 to
11.2 ns/day.
