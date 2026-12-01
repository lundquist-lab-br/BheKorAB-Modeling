# =====================================================================
# Restrained KorA2:KorB2 on the 40 bp trw operator - system build
#
# Solute: Boltz-2 model 50 of korab_dimer_trw40_195 (2 KorA + 2 KorB +
#   40 bp, 12 force restraints).  Chosen from the 179 models of that run
#   passing the project screen (DS1 join, both AT-hooks inserted and
#   clean, KorA dimer engaged in the major groove, no hook clash) by two
#   filters then a rank:
#   (1) NOT PRE-BUCKLED.  The KorB oligomerisation helix buckles at
#       residues 20-25 and this project treats that as irreversible, so a
#       donor must start with O20-N24 and O21-N25 under 3.5 A in BOTH
#       chains.  Model 50: worst of the four is 3.44 A.
#   (2) NO CLASH ANYWHERE, not only in the hook region: zero heavy-atom
#       contacts below 2.0 A.
#   Ranked on ipTM among what remained: 0.917, the highest in the run.
#   KorA reading-face major-groove contacts 16; DS1 contacts 119, DS2 0.
#
# DNA: ATATTTTATAATCAAAATTGAAATAATGATAAAAAAGTGT, native trw-island
#   context with the kor box at positions 11-30, so 10 bp of real
#   flanking sequence each side.  The termini are flank rather than
#   operator, but they are still restrained (terminal_bp.txt) to stop the
#   duplex unravelling inward.
#
# PROTONATION.  KorB His39 and His52 -> HSD, KorA His69 -> HSE, the
#   established convention here.  No cysteines.  Standard charge states.
#
# CELL: ORIENTED RECTANGULAR, 164 x 113 x 88 A, solvated 3% oversize.
#   Sized by the SAME rule as the KorB tetramer v4 rebuild, which is the only
#   arm of this project that ran 40 bp DNA systems free of any orientational
#   restraint and cleared every production frame at 12 A.  Those cells give
#   15 to 24 A of clearance per side (cis solute 151.0 x 44.4 x 67.6 in
#   186.1 x 93.1 x 98.2, i.e. 17.6 / 24.3 / 15.3 A; straddle 15.3 / 13.7 /
#   19.5 A) at 160,107 and 146,625 atoms.  This solute is 128.3 x 68.7 x
#   43.4 A, so 164 x 113 x 88 gives 17.9 / 22.1 / 22.3 A and about 155,000
#   atoms: the same clearance and the same size as the tetramers.
#   The segment PDBs are pre-rotated onto the solute's principal axes
#   (proper rotation, det +1, internal distances unchanged to 1e-4 A) so the
#   rod lies along x, which is what lets a rectangular cell be this tight.
#   NO orientational colvar, matching the tetramer v4 inputs.  For scale,
#   this cell is MORE tilt-tolerant than the one it copies: minimum image
#   clearance at 10 degrees of tilt is 11.5 A here against 2.7 A for v4 cis.
#   The tetramer runs stayed at 4 to 7 degrees, and the v3 analysis found
#   image approach correlated only moderately with tilt (Spearman -0.52),
#   so box size rather than tumbling is the thing to buy.
# Salt: 150 mM KCl, matching every other system of this project.
# =====================================================================
package require psfgen
package require solvate
package require autoionize

set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_dimer_trw40
set T $B/../toppar
set LX 164.0 ; set LY 113.0 ; set LZ 88.0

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
    for {set i 2} {$i <= 40} {incr i} { patch DEOX $s:$i }
}
regenerate angles dihedrals

foreach s {PROA PROB PROC PROD DNAA DNAB} { coordpdb $B/$s.pdb $s }
guesscoord
writepsf $B/dry.psf
writepdb $B/dry.pdb
resetpsf

# ---- the segment PDBs arrive already centred and principal-axis aligned,
#      but psfgen rebuilds hydrogens, so recentre on the heavy-atom solute.
mol new $B/dry.psf type psf waitfor all
mol addfile $B/dry.pdb type pdb waitfor all
set all [atomselect top all]
$all moveby [vecscale -1.0 [measure center $all]]
set mm [measure minmax $all]
set ext [vecsub [lindex $mm 1] [lindex $mm 0]]
puts "SOLUTE EXTENT: $ext   CELL: $LX $LY $LZ"
puts "CLEARANCE PER SIDE: [vecscale 0.5 [vecsub [list $LX $LY $LZ] $ext]]"
$all writepdb $B/centered.pdb
mol delete all

# ---- solvate (3% oversize for NPT contraction) -----------------------
set HX [expr {1.03*$LX/2.0}] ; set HY [expr {1.03*$LY/2.0}] ; set HZ [expr {1.03*$LZ/2.0}]
solvate $B/dry.psf $B/centered.pdb -o $B/solvated \
    -minmax [list [list -$HX -$HY -$HZ] [list $HX $HY $HZ]]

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
autoionize -psf $B/solvated.psf -pdb $B/solvated.pdb -o $B/korab_trw40 \
    -nions [list [list POT $nkcl] [list CLA $ncla]] -from 5 -between 5 -seed 30112026

# ---- checks and restraint reference ----------------------------------
mol new $B/korab_trw40.psf type psf waitfor all
mol addfile $B/korab_trw40.pdb type pdb waitfor all
set a [atomselect top all]
set q 0 ; foreach cc [$a get charge] { set q [expr {$q + $cc}] }
set mm [measure minmax $a]
puts "CHECK: [$a num] atoms, net charge [format %.4f $q], cell [format {%.2f %.2f %.2f} {*}[vecsub [lindex $mm 1] [lindex $mm 0]]]"
puts "CHECK: protein [[atomselect top protein] num]  nucleic [[atomselect top nucleic] num]  waters [[atomselect top {water and name OH2}] num]"
puts "CHECK: KorB [[atomselect top {segname PROA PROB}] num]  KorA [[atomselect top {segname PROC PROD}] num]"
set nds2 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 25 to 48 and noh"] [atomselect top "segname PROB and resid 25 to 48 and noh"]] 0]]
set nds1 [llength [lindex [measure contacts 4.0 [atomselect top "segname PROA and resid 1 to 24 and noh"] [atomselect top "segname PROB and resid 1 to 24 and noh"]] 0]]
puts "CHECK: KorB-KorB contacts  DS1 $nds1  DS2 $nds2   (expect DS1 >> DS2)"
foreach s {PROA PROB} {
    foreach {i j} {20 24 21 25} {
        set o [atomselect top "segname $s and resid $i and name O"]
        set n [atomselect top "segname $s and resid $j and name N"]
        puts [format "CHECK: buckle %s O%d-N%d %.2f A  (must be < 3.5)" $s $i $j \
              [veclength [vecsub [lindex [$o get {x y z}] 0] [lindex [$n get {x y z}] 0]]]]
        $o delete ; $n delete
    }
}
# `measure contacts` returns INDEX PAIRS, not distances, so the minimum is
# computed explicitly here.  The guanidinium selection is six atoms, so the
# double loop is cheap.
proc mindist {sel1 sel2} {
    set best 1e9
    foreach p [$sel1 get {x y z}] {
        foreach q [$sel2 get {x y z}] {
            set d [veclength [vecsub $p $q]]
            if {$d < $best} { set best $d }
        }
    }
    return $best
}
foreach s {PROA PROB} {
    set g [atomselect top "segname $s and resid 66 68 and name NH1 NH2 NE"]
    set acc [atomselect top "nucleic and name N3 O2 N2"]
    puts [format "CHECK: hook %s min guanidinium-acceptor %.2f A  (inserted if < 4.0)" \
          $s [mindist $g $acc]]
    $g delete ; $acc delete
}
set kb [atomselect top "segname PROA PROB and noh"]
set nu [atomselect top "nucleic and noh"]
puts [format "CHECK: KorB-DNA closest heavy-atom approach %.2f A" [mindist $kb $nu]]
$kb delete ; $nu delete
set sol [atomselect top "(protein or nucleic) and noh"]
set cl [atomselect top "(protein or nucleic) and noh and within 2.2 of (name POT CLA)"]
puts "CHECK: ions within 2.2 A of solute: [$cl num]"
$cl delete ; $sol delete
$a set beta 0
[atomselect top "(protein or nucleic) and not hydrogen"] set beta 0.2
[atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
[atomselect top "nucleic and name P O1P O2P O5' C5' C4' C3' O3'"] set beta 1.0
$a writepdb $B/restraints_graded.ref
$a set beta 0
$a writepdb $B/korab_trw40_ref.pdb
mol delete all
puts "BUILD_OK"
quit
