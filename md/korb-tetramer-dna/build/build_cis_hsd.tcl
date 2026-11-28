# build_cis_hsd.tcl -- rebuild the cis (non-straddling) KorB tetramer+DNA system
# with His39 = HSD. Solute coordinates are the last frame of the completed 10 ns
# kcl_150mM production run, so the solute is already equilibrated; only the ion
# atmosphere has to re-converge.
package require psfgen
mol new /scratch/unifesp/dmpi/karl.lundquist/BheKorB/tetramer_w_DNA/kcl_150mM/korb_kcl.psf type psf waitfor all
mol addfile /scratch/unifesp/dmpi/karl.lundquist/BheKorB/tetramer_w_DNA/kcl_150mM/step2_kcl_prod.restart.coor type namdbin waitfor all
set hs [atomselect top "resname HSP"]
puts "HSP_ATOMS_BEFORE [$hs num] resids [lsort -unique [$hs get resid]]"
$hs set resname HSD
$hs delete
# recentre the solute bounding box on the origin (solvate -minmax is origin-centred)
set sol [atomselect top "protein or nucleic"]
set mm [measure minmax $sol]
set ctr [vecscale 0.5 [vecadd [lindex $mm 0] [lindex $mm 1]]]
set allat [atomselect top all]
$allat moveby [vecinvert $ctr]
puts "RECENTRED by [vecinvert $ctr]; solute now [measure minmax $sol]"
$allat delete; $sol delete
file mkdir chains
foreach ch {A B C D} {
    set s [atomselect top "segname PRO$ch and noh and not name CAY CY OY NT"]
    puts "PRO$ch [$s num]"
    $s writepdb chains/pro$ch.pdb
    $s delete
}
foreach {seg f} {DNAA dnaA DNAB dnaB} {
    set s [atomselect top "segname $seg and noh"]
    puts "$seg [$s num]"
    $s writepdb chains/$f.pdb
    $s delete
}
mol delete all

resetpsf
topology ../toppar/top_all36_prot.rtf
topology ../toppar/top_all36_na.rtf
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
writepsf cis_dry.psf
writepdb cis_dry.pdb
puts "PSFGEN_DONE"

mol new cis_dry.psf type psf waitfor all
mol addfile cis_dry.pdb type pdb waitfor all
set a [atomselect top all]
puts "DRY_ATOMS [$a num]  DRY_CHARGE [format %.4f [vecsum [$a get charge]]]"
$a delete
mol delete all

package require solvate
package require autoionize
solvate cis_dry.psf cis_dry.pdb -minmax {{-89.622 -45.023 -35.153} {89.622 45.023 35.153}} -o cis_wb
autoionize -psf cis_wb.psf -pdb cis_wb.pdb -sc 0.15 -cation POT -anion CLA -o korb_cis
puts "IONISE_DONE"

mol new korb_cis.psf type psf waitfor all
mol addfile korb_cis.pdb type pdb waitfor all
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
writeref "(protein or nucleic) and noh" restraints_heavy.ref
puts "ALL_DONE"
quit
