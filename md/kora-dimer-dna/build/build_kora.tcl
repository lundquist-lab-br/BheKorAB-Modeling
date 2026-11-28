# =====================================================================
# KorA dimer on the 20-bp kor box - system build (23 Nov 2026)
#
# Solute: AlphaFold 3 model_0 of 2 x BheKorA (97 aa) + the 20-bp kor box
#   consensus duplex (ATTAAAATTATAATAATGAT / ATCATTATTATAATTTTAAT),
#   the model the manuscript describes.  Heavy atoms only; hydrogens are
#   built by psfgen.  His69 -> HSE: its NE2 donates to Asn81 OD1 of the
#   partner protomer at 3.28 A, so Ne2 must carry the proton.
# 5'-terminal phosphates were removed and 5TER (5'-OH) applied.
#
# Box: CUBIC, 114 A, 18 A minimum padding.  Cubic deliberately: it removes
#   any need for an orientational restraint, so no colvars anywhere in this
#   system.
# Salt: 150 mM KCl, matching the tetramer+DNA systems of this project.
#
# Replicate design: ONE build, ONE equilibration, three production replicas
#   differing only in velocity seed - the tetramer convention, not the
#   DS1-dimer convention (which re-places ions per replica).
# =====================================================================
package require psfgen
package require solvate
package require autoionize

set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/kora_dimer_DNA
set T $B/../toppar
set L 114.0
set H [expr {$L/2.0}]

topology $T/top_all36_prot.rtf
topology $T/top_all36_na.rtf

segment PROA { pdb $B/PROA.pdb }
segment PROB { pdb $B/PROB.pdb }
segment DNAA { pdb $B/DNAA.pdb ; first 5TER ; last 3TER }
segment DNAB { pdb $B/DNAB.pdb ; first 5TER ; last 3TER }

foreach s {DNAA DNAB} {
    patch DEO5 $s:1
    for {set i 2} {$i <= 20} {incr i} { patch DEOX $s:$i }
}
regenerate angles dihedrals

coordpdb $B/PROA.pdb PROA
coordpdb $B/PROB.pdb PROB
coordpdb $B/DNAA.pdb DNAA
coordpdb $B/DNAB.pdb DNAB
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

# ---- solvate to the cubic cell (3% oversize for NPT contraction) -----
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
autoionize -psf $B/solvated.psf -pdb $B/solvated.pdb -o $B/kora_dna \
    -nions [list [list POT $nkcl] [list CLA $ncla]] -from 5 -between 5 -seed 20112026

# ---- checks and restraint reference ----------------------------------
mol new $B/kora_dna.psf type psf waitfor all
mol addfile $B/kora_dna.pdb type pdb waitfor all
set a [atomselect top all]
set q 0 ; foreach cc [$a get charge] { set q [expr {$q + $cc}] }
set mm [measure minmax $a]
puts "CHECK: [$a num] atoms, net charge [format %.4f $q], cell [format {%.2f %.2f %.2f} {*}[vecsub [lindex $mm 1] [lindex $mm 0]]]"
puts "CHECK: protein [[atomselect top protein] num]  nucleic [[atomselect top nucleic] num]  waters [[atomselect top {water and name OH2}] num]"
$a set beta 0
[atomselect top "(protein or nucleic) and not hydrogen"] set beta 0.2
[atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
[atomselect top "nucleic and name P O1P O2P O5' C5' C4' C3' O3'"] set beta 1.0
$a writepdb $B/restraints_graded.ref
$a set beta 0
$a writepdb $B/kora_dna_ref.pdb
mol delete all
puts "BUILD_OK"
quit
