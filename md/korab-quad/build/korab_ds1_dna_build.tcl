# =====================================================================
# DS1-joined KorA2:KorB2 on the 20-bp kor box - system build
#
# Solute: Boltz-2 model 335 of KorAx2_KorBx2_no_DNA, a DS1-joined
#   KorA2:KorB2 complex (58 KorB-KorB contacts across DS1, ZERO across
#   DS2) in which one intact KorA dimer grips both KorB protomers
#   (200 contacts to the weaker-held protomer) and the two DNA-binding
#   domains point the SAME way (hook-axis 54.3 deg, close to the DS1
#   ensemble median of 58.6, against 157.2 deg for the DS2 donor model
#   200).  ipTM 0.792, confidence 0.750.
#
#   Donor choice, two filters then a rank.
#   (1) NOT PRE-BUCKLED.  The KorB oligomerisation helix can buckle at
#       residues 20-25, breaking the backbone hydrogen bonds O20-N24 and
#       O21-N25 and swinging the helix bend from about 17 deg to 47 deg;
#       this project's earlier MD established that the buckle is
#       effectively irreversible once formed.  Only 4 of the 1000 KorB
#       chains in this 500-model ensemble start buckled, and only 2 of
#       500 models have BOTH chains buckled.  An earlier pass chose
#       model 85, which is one of those two: O20-N24 4.64/4.63 A and
#       O21-N25 5.18/5.09 A, bend 35.0/31.5 deg.  Starting there would
#       pre-commit the DS1 runs to the buckled branch and confound the
#       comparison with the DS2 systems.  Model 335 is intact:
#       O20-N24 2.95/2.94 A, O21-N25 3.17/3.13 A, no i,i+4 hydrogen bond
#       in residues 2-32 open beyond 3.5 A, bend 16.7 deg.
#   (2) PLACES CLEANLY ON THE DUPLEX, so that the same donor can serve
#       the companion ../korab_ds1_dna system.  Ranking by confidence
#       alone picks model 275, which drives KorA's Met1/Ile2 backbone
#       into the phosphates (10 backbone-backbone contacts under 2.0 A),
#       the worst of the 25 screened.  Model 335 has none.
#   Among the 21 candidates passing both filters, model 335 has the most
#   canonical unbuckled bend, the most typical DS1 DBD arrangement and
#   the best interface scores.  One donor serves both DS1 systems, as
#   model 200 serves both DS2 systems.  See ds1_donor_screen.csv and
#   buckle_scan.csv.
#
#   Its KorA dimer was superposed on the KorA dimer of Boltz-2 model 225
#   of KorAx2_DNA_Seubert-20bp, the same duplex donor used for the DS2
#   arriving state, and that DNA carried across.  Fit: 194 CA, 5.60 A.
#
# WHY THIS CONSTRUCT.  It is the DS1 comparator for the arriving state in
#   ../korab_arriving.  Both were built the same way, so they differ only
#   in the KorB-KorB join.  Here both KorB protomers land 10.9 and 11.3 A
#   off the duplex with no contact, against 17.3 A for the DS2 complex.
#   The question: can a complex whose DBDs are NOT swapped deliver its
#   AT-hooks to the minor groove, or is DS2 specifically required?
#
# KNOWN STRAIN IN THE START STRUCTURE.  Four KorA atoms sit under 2.0 A of
#   DNA, all Arg27 side chain against phosphate, on both chains; there is
#   NO backbone-backbone overlap.  Arg27 is a reading-face residue that
#   belongs near the phosphate, just not at 0.45 A.  Side chains carry
#   k = 0.2 kcal/mol/A^2 in the graded reference against 1.0 for backbone,
#   so restrained minimisation clears these without moving the backbone.
#
# PROTONATION.  KorB His39 and His52 -> HSD, KorA His69 -> HSE, matching
#   the established convention for this project.  No cysteines in either
#   protein.  All Asp/Glu/Lys/Arg at standard charge states.
#
# Box: CUBIC, 125 A target, so the solvate box is 128.75 A after the 3%
#   oversize that lets NPT contract onto it.  Solute heavy-atom extent
#   99.7 x 39.5 x 100.8 A, giving 12.1 A clearance on the tightest side.
#   Cubic deliberately, so that no orientational restraint is needed and
#   no colvars appear anywhere.
# Salt: 150 mM KCl, matching the other systems of this project.
#
# The terminal base pairs are restrained by extraBonds throughout, since
#   the duplex IS the kor box with no flanking pairs and fraying has
#   nowhere harmless to go.  See terminal_bp.txt.
# =====================================================================
package require psfgen
package require solvate
package require autoionize

set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_ds1_dna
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
autoionize -psf $B/solvated.psf -pdb $B/solvated.pdb -o $B/korab_ds1_dna \
    -nions [list [list POT $nkcl] [list CLA $ncla]] -from 5 -between 5 -seed 25112026

# ---- checks and restraint reference ----------------------------------
mol new $B/korab_ds1_dna.psf type psf waitfor all
mol addfile $B/korab_ds1_dna.pdb type pdb waitfor all
set a [atomselect top all]
set q 0 ; foreach cc [$a get charge] { set q [expr {$q + $cc}] }
set mm [measure minmax $a]
puts "CHECK: [$a num] atoms, net charge [format %.4f $q], cell [format {%.2f %.2f %.2f} {*}[vecsub [lindex $mm 1] [lindex $mm 0]]]"
puts "CHECK: protein [[atomselect top protein] num]  nucleic [[atomselect top nucleic] num]  waters [[atomselect top {water and name OH2}] num]"
puts "CHECK: KorB [[atomselect top {segname PROA PROB}] num]  KorA [[atomselect top {segname PROC PROD}] num]"
set nds2 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 25 to 48 and noh"] [atomselect top "segname PROB and resid 25 to 48 and noh"]] 0]]
set nds1 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 1 to 24 and noh"] [atomselect top "segname PROB and resid 1 to 24 and noh"]] 0]]
puts "CHECK: KorB-KorB contacts  DS1 $nds1  DS2 $nds2"
puts "CHECK: KorB-DNA min distance [format %.2f [lindex [measure contacts 25.0 [atomselect top {segname PROA PROB}] [atomselect top nucleic]] 0 0]]"
# the oligomerisation helix must start UNBUCKLED: both bonds well under 3.5 A
foreach s {PROA PROB} {
    foreach {i j} {20 24 21 25} {
        set o [atomselect top "segname $s and resid $i and name O"]
        set n [atomselect top "segname $s and resid $j and name N"]
        puts [format "CHECK: buckle %s O%d-N%d %.2f A" $s $i $j \
              [veclength [vecsub [lindex [$o get {x y z}] 0] [lindex [$n get {x y z}] 0]]]]
        $o delete ; $n delete
    }
}
$a set beta 0
[atomselect top "(protein or nucleic) and not hydrogen"] set beta 0.2
[atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
[atomselect top "nucleic and name P O1P O2P O5' C5' C4' C3' O3'"] set beta 1.0
$a writepdb $B/restraints_graded.ref
$a set beta 0
$a writepdb $B/korab_ds1_dna_ref.pdb
mol delete all
puts "BUILD_OK"
quit
