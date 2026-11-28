# build2_straddle.tcl -- straddling system rebuilt with His39 = HSD
package require psfgen
resetpsf
topology ../toppar/top_all36_prot.rtf
topology ../toppar/top_all36_na.rtf
pdbalias atom ILE CD1 CD
foreach ch {A B C D} {
    segment PRO$ch { first ACE
        last  CT2
        pdb chains/pro$ch.pdb }
}
foreach {seg f} {DNAA dnaA DNAB dnaB} {
    segment $seg { first 5TER
        last  3TER
        pdb chains/$f.pdb }
    patch DEO5 $seg:1
    for {set i 2} {$i <= 40} {incr i} { patch DEOX $seg:$i }
}
regenerate angles dihedrals
foreach ch {A B C D} { coordpdb chains/pro$ch.pdb PRO$ch }
coordpdb chains/dnaA.pdb DNAA
coordpdb chains/dnaB.pdb DNAB
guesscoord
writepsf straddle_dry.psf
writepdb straddle_dry.pdb
puts "PSFGEN_DONE"
mol new straddle_dry.psf type psf waitfor all
mol addfile straddle_dry.pdb type pdb waitfor all
set a [atomselect top all]
puts "DRY_ATOMS [$a num]  DRY_CHARGE [format %.4f [vecsum [$a get charge]]]"
$a delete
mol delete all
package require solvate
package require autoionize
solvate straddle_dry.psf straddle_dry.pdb -minmax {{-84.25 -41.75 -40.25} {84.25 41.75 40.25}} -o straddle_wb
autoionize -psf straddle_wb.psf -pdb straddle_wb.pdb -sc 0.15 -cation POT -anion CLA -o korb_straddle
puts "IONISE_DONE"
mol new korb_straddle.psf type psf waitfor all
mol addfile korb_straddle.pdb type pdb waitfor all
set a [atomselect top all]
puts "FINAL_ATOMS [$a num]  FINAL_CHARGE [format %.5f [vecsum [$a get charge]]]"
foreach s {POT CLA} { set t [atomselect top "name $s"]; puts "N_$s [$t num]"; $t delete }
set w [atomselect top "water and name OH2"]; puts "N_WATER [$w num]"; $w delete
set h [atomselect top "resname HSP"]; puts "HSP_REMAINING [$h num]"; $h delete
$a delete
proc writeref {seltext fname} {
    set x [atomselect top all]; $x set beta 0; $x set occupancy 0
    set s [atomselect top $seltext]; $s set beta 1.0
    puts "REF $fname [$s num]"
    $x writepdb $fname; $x delete; $s delete
}
set x [atomselect top all]; $x set beta 0; $x set occupancy 0
set side [atomselect top "(protein or nucleic) and noh"]; $side set beta 0.2
set bb [atomselect top "(protein and name N CA C O) or (nucleic and name P O1P O2P O5' C5' C4' C3' O3')"]
$bb set beta 1.0
puts "GRADED side [$side num] bb [$bb num]"
$x writepdb restraints_graded.ref
$x delete; $side delete; $bb delete
puts "ALL_DONE"
quit
