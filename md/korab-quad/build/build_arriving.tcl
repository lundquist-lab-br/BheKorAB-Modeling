# =====================================================================
# KorAB "arriving state" on the 20-bp kor box - system build
#
# Solute: a composite.  The KorA2:KorB2 complex is Boltz-2 model 200 of
#   KorAx2_KorBx2_no_DNA, the highest-confidence DS2-joined member of
#   that 500-model ensemble (confidence 0.777) in which one intact KorA
#   dimer grips both KorB protomers.  Its KorA dimer was superposed on
#   the KorA dimer of Boltz-2 model 225 of KorAx2_DNA_Seubert-20bp, the
#   highest-confidence clash-free KorA dimer on the kor box (confidence
#   0.873, ipTM 0.961, 10 major-groove base contacts, no minor-groove
#   contact), and the DNA of that model was carried across.
#   Fit: 194 CA, RMSD 4.60 A.
#
# WHY THIS CONSTRUCT.  In the no-DNA ensemble the DS2-joined KorAB
#   dimer has its two DNA-binding domains pointing to opposite sides
#   (hook-axis angle 157 deg in this donor, median 152 deg over 196
#   DS2 models, against 59 deg for DS1).  Placing it on DNA through
#   KorA alone leaves both KorB DBDs 17.3 A off the duplex with no
#   contact.  The simulation asks whether the DBDs then rotate in and
#   engage the minor groove, and whether the KorA dimer changes shape
#   as they do.
#
# KNOWN STRAIN IN THE START STRUCTURE.  The KorA dimer is not in the
#   same conformation in the two donors: body residues 1-83 differ by
#   mean 1.99 A CA (max 5.19) and the C-terminal tail 84-97 by mean
#   10.42 A.  Within the body the 48-55 reading loop carries the
#   difference (Gln51 5.19 A, Arg52 5.18 A, Thr50 4.13 A).  After the
#   fit, two KorA side-chain atoms lie under 2.0 A of DNA (Arg27 NH2 at
#   0.96 and 1.35 A) and four under 2.5 A; all are side chains of the
#   reading face, no backbone contact.  Minimisation with graded
#   restraints is expected to clear them.  The C-terminal tail is the
#   least confident part of both donors (pLDDT 51.4 against 74-87
#   elsewhere), so its placement carries little weight.
#
# PROTONATION.  KorB His39 and His52 -> HSD, KorA His69 -> HSE, matching
#   the established convention for this project.  No cysteines in either
#   protein.  All Asp/Glu/Lys/Arg at standard charge states.
#
# Box: CUBIC, 125 A.  Solute heavy-atom extent 84.6 x 85.5 x 100.8 A
#   (elongated because the KorB protomers project away from the duplex),
#   so clearance is 12.1 A per side.  Cubic deliberately, so that no
#   orientational restraint is needed and no colvars appear anywhere.
# Salt: 150 mM KCl, matching the other systems of this project.
#
# The terminal base pairs are restrained by extraBonds throughout, since
#   the duplex IS the kor box with no flanking pairs and fraying has
#   nowhere harmless to go.  See extrabonds_termini.txt.
# =====================================================================
package require psfgen
package require solvate
package require autoionize

set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_arriving
set T $B/../toppar
set L 125.0
set H [expr {$L/2.0}]

topology $T/top_all36_prot.rtf
topology $T/top_all36_na.rtf

segment PROA { pdb $B/PROA.pdb }
segment PROB { pdb $B/PROB.pdb }
segment PROC { pdb $B/PROC.pdb }
segment PROD { pdb $B/PROD.pdb }
segment DNAA { pdb $B/DNAA.pdb ; first 5TER ; last 3TER }
segment DNAB { pdb $B/DNAB.pdb ; first 5TER ; last 3TER }

foreach s {DNAA DNAB} {
    patch DEO5 $s:1
    for {set i 2} {$i <= 20} {incr i} { patch DEOX $s:$i }
}
regenerate angles dihedrals

foreach s {PROA PROB PROC PROD DNAA DNAB} { coordpdb $B/$s.pdb $s }
guesscoord
writepsf $B/dry.psf
writepdb $B/dry.pdb
resetpsf

# ---- centre the solute in the cubic cell -----------------------------
mol new $B/dry.psf type psf waitfor all
mol addfile $B/dry.pdb type pdb waitfor all
set all [atomselect top all]
$all moveby [vecscale -1.0 [measure center $all]]
set mm [measure minmax $all]
puts "SOLUTE EXTENT: [vecsub [lindex $mm 1] [lindex $mm 0]]  CELL: $L"
puts "CLEARANCE PER SIDE: [vecscale 0.5 [vecsub [list $L $L $L] [vecsub [lindex $mm 1] [lindex $mm 0]]]]"
$all writepdb $B/centered.pdb
mol delete all

# ---- solvate (3% oversize for NPT contraction) -----------------------
set HS [expr {1.03*$H}]
solvate $B/dry.psf $B/centered.pdb -o $B/solvated \
    -minmax [list [list -$HS -$HS -$HS] [list $HS $HS $HS]]

# ---- 150 mM KCl ------------------------------------------------------
mol new $B/solvated.psf type psf waitfor all
mol addfile $B/solvated.pdb type pdb waitfor all
set nwat [[atomselect top "water and name OH2"] num]
set q 0
foreach cc [[atomselect top "not water"] get charge] { set q [expr {$q + $cc}] }
set q [expr {round($q)}]
mol delete all
set nkcl [expr {int(round(150.0/1000.0 * $nwat / 55.5))}]
set ncla [expr {$nkcl + $q}]
puts "IONS: waters $nwat | solute charge $q | POT $nkcl | CLA $ncla"
puts "NOMINAL KCl: [format %.1f [expr {55.5*1000.0*$nkcl/$nwat}]] mM"
autoionize -psf $B/solvated.psf -pdb $B/solvated.pdb -o $B/korab_arriving \
    -nions [list [list POT $nkcl] [list CLA $ncla]] -from 5 -between 5 -seed 25112026

# ---- checks and restraint reference ----------------------------------
mol new $B/korab_arriving.psf type psf waitfor all
mol addfile $B/korab_arriving.pdb type pdb waitfor all
set a [atomselect top all]
set q 0 ; foreach cc [$a get charge] { set q [expr {$q + $cc}] }
set mm [measure minmax $a]
puts "CHECK: [$a num] atoms, net charge [format %.4f $q], cell [format {%.2f %.2f %.2f} {*}[vecsub [lindex $mm 1] [lindex $mm 0]]]"
puts "CHECK: protein [[atomselect top protein] num]  nucleic [[atomselect top nucleic] num]  waters [[atomselect top {water and name OH2}] num]"
puts "CHECK: KorB [[atomselect top {segname PROA PROB}] num]  KorA [[atomselect top {segname PROC PROD}] num]"
puts "CHECK: KorB-DNA min distance [format %.2f [lindex [measure contacts 25.0 [atomselect top {segname PROA PROB}] [atomselect top nucleic]] 0 0]]"
$a set beta 0
[atomselect top "(protein or nucleic) and not hydrogen"] set beta 0.2
[atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
[atomselect top "nucleic and name P O1P O2P O5' C5' C4' C3' O3'"] set beta 1.0
$a writepdb $B/restraints_graded.ref
$a set beta 0
$a writepdb $B/korab_arriving_ref.pdb
mol delete all
puts "BUILD_OK"
quit
