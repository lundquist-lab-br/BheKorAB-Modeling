# =====================================================================
# KorA2:KorB2 DS2-joined complex, NO DNA - system build
#
# Solute: Boltz-2 model 200 of KorAx2_KorBx2_no_DNA, the highest
#   confidence DS2-joined member of that 500-model ensemble
#   (confidence 0.777) in which one intact KorA dimer grips both KorB
#   protomers and the two DNA-binding domains point to opposite sides
#   (hook-axis angle 157 deg in this donor, median 152 deg over the 196
#   DS2 models, against 59 deg for DS1).
#
# WHY THIS CONSTRUCT.  It is the DNA-free control for the arriving-state
#   run in ../korab_arriving.  The two systems use the SAME four protein
#   chains at the SAME internal geometry - the composite differs only by
#   a rigid-body transform that brought the KorA dimer onto the kor box -
#   so any difference between the trajectories is attributable to the
#   duplex and not to a different starting conformation.  The question
#   it answers: does the DS2 complex hold its swapped-DBD arrangement on
#   its own, or does that arrangement require DNA (or decay without it)?
#
# PROTONATION.  KorB His39 and His52 -> HSD, KorA His69 -> HSE, matching
#   the established convention for this project.  No cysteines in either
#   protein.  All Asp/Glu/Lys/Arg at standard charge states.
#
# Box: CUBIC, 110 A.  Solute heavy-atom extent 71.5 x 85.5 x 85.2 A, so
#   clearance is 12.2 A on the tightest side, matching the 12.1 A of the
#   arriving-state box.  Cubic deliberately, so that no orientational
#   restraint is needed and no colvars appear anywhere.
# Salt: 150 mM KCl, matching the other systems of this project.
#
# No extraBonds: there is no DNA to fray.
# =====================================================================
package require psfgen
package require solvate
package require autoionize

set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_nodna
set T $B/../toppar
set L 110.0
set H [expr {$L/2.0}]

topology $T/top_all36_prot.rtf

segment PROA { pdb $B/PROA.pdb }
segment PROB { pdb $B/PROB.pdb }
segment PROC { pdb $B/PROC.pdb }
segment PROD { pdb $B/PROD.pdb }
regenerate angles dihedrals

foreach s {PROA PROB PROC PROD} { coordpdb $B/$s.pdb $s }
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
autoionize -psf $B/solvated.psf -pdb $B/solvated.pdb -o $B/korab_nodna \
    -nions [list [list POT $nkcl] [list CLA $ncla]] -from 5 -between 5 -seed 25112026

# ---- checks and restraint reference ----------------------------------
mol new $B/korab_nodna.psf type psf waitfor all
mol addfile $B/korab_nodna.pdb type pdb waitfor all
set a [atomselect top all]
set q 0 ; foreach cc [$a get charge] { set q [expr {$q + $cc}] }
set mm [measure minmax $a]
puts "CHECK: [$a num] atoms, net charge [format %.4f $q], cell [format {%.2f %.2f %.2f} {*}[vecsub [lindex $mm 1] [lindex $mm 0]]]"
puts "CHECK: protein [[atomselect top protein] num]  waters [[atomselect top {water and name OH2}] num]"
puts "CHECK: KorB [[atomselect top {segname PROA PROB}] num]  KorA [[atomselect top {segname PROC PROD}] num]"
# the two KorB protomers must still be joined through DS2, not DS1
set nds2 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 25 to 48 and noh"] [atomselect top "segname PROB and resid 25 to 48 and noh"]] 0]]
set nds1 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 1 to 24 and noh"] [atomselect top "segname PROB and resid 1 to 24 and noh"]] 0]]
puts "CHECK: KorB-KorB contacts  DS2 $nds2  DS1 $nds1"
$a set beta 0
[atomselect top "protein and not hydrogen"] set beta 0.2
[atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
$a writepdb $B/restraints_graded.ref
$a set beta 0
$a writepdb $B/korab_nodna_ref.pdb
mol delete all
puts "BUILD_OK"
quit
