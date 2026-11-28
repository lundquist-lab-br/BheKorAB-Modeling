# =========================================================================
# KorB DS1 dimer (DNA-free) - CHARMM36m system build
#
# Stage 1 (this script): psfgen -> solvate -> autoionize
#   argv: <condition_name> <kcl_mM> <mgcl2_mM> <n_replicas> <padding_A>
#
# Solute   : chains A+B of BheKorB_dimer/.../rank_457_model_464.pdb, the
#            best DS1-interface member of the 1,000-model Tamarind/Boltz
#            ensemble (ipTM 0.499, 100% of interface residues in the DS1 set),
#            rigid-body reoriented onto its principal axes to minimise box
#            volume. NOT otherwise modified.
# Termini  : NTER / CTER (charged), i.e. the real 89-residue protein.
#            The tetramer+DNA systems use neutral ACE/CT2 caps instead; here
#            the N-terminus sits three residues from the D4/E5/E8 patch that
#            this experiment measures, so the physical charge is kept.
#            To match the tetramer convention instead, set TERMINI below.
# His      : HSD at His39 and His52 (project convention, settled by PROPKA
#            on an equilibrated ensemble).
# Ions     : one solvated box per condition; autoionize is then run once per
#            replica with a different seed, so every replica gets an
#            INDEPENDENT initial ion placement on identical water coordinates.
#            That is the point of the design: Mg2+ does not exchange on MD
#            timescales, so the ensemble over replicas replaces exchange
#            within a run.
# =========================================================================

set cond    [lindex $argv 0]
set kcl_mM  [lindex $argv 1]
set mg_mM   [lindex $argv 2]
set nrep    [lindex $argv 3]
set pad     [lindex $argv 4]

set TERMINI "NTER CTER"   ;# alternative: "ACE CT2" (tetramer convention)

package require psfgen
package require solvate
package require autoionize

set topdir [file join $env(VMDDIR) plugins noarch tcl]
set toprtf [lindex [glob $topdir/readcharmmtop*/top_all36_prot.rtf] 0]
puts "TOPOLOGY: $toprtf"

file mkdir $cond
topology $toprtf
pdbalias residue HIS HSD
pdbalias atom ILE CD1 CD

foreach {seg pdb} {PROA model/chainA.pdb PROB model/chainB.pdb} {
    segment $seg {
        pdb $pdb
        first [lindex $TERMINI 0]
        last  [lindex $TERMINI 1]
        mutate 39 HSD
        mutate 52 HSD
    }
    coordpdb $pdb $seg
}
guesscoord
regenerate angles dihedrals
writepsf $cond/dry.psf
writepdb $cond/dry.pdb
resetpsf

# ---- solvate once for this condition -------------------------------------
mol delete all
mol new $cond/dry.psf
mol addfile $cond/dry.pdb
set all [atomselect top all]
set mm [measure minmax $all]
set lo [lindex $mm 0]
set hi [lindex $mm 1]
puts "SOLUTE EXTENT: [vecsub $hi $lo]"
solvate $cond/dry.psf $cond/dry.pdb -o $cond/solvated \
    -minmax [list [vecsub $lo [list $pad $pad $pad]] [vecadd $hi [list $pad $pad $pad]]]
mol delete all

# ---- ion counts ----------------------------------------------------------
mol new $cond/solvated.psf
mol addfile $cond/solvated.pdb
set wat [atomselect top "water and name OH2"]
set nwat [$wat num]
set allsel [atomselect top all]
set qsolute 0
foreach q [[atomselect top "not water"] get charge] { set qsolute [expr {$qsolute + $q}] }
set qsolute [expr {round($qsolute)}]
mol delete all

# n_ion = c[M] * n_water / 55.5   (standard autoionize relation)
set nkcl [expr {int(round($kcl_mM/1000.0 * $nwat / 55.5))}]
set nmg  [expr {int(round($mg_mM/1000.0  * $nwat / 55.5))}]
set ncla [expr {$nkcl + 2*$nmg + $qsolute}]
puts "IONS: waters $nwat | solute charge $qsolute | POT $nkcl | MG $nmg | CLA $ncla"
puts "NOMINAL: KCl [format %.1f [expr {55.5*1000.0*$nkcl/$nwat}]] mM | MgCl2 [format %.1f [expr {55.5*1000.0*$nmg/$nwat}]] mM"

set ionlist [list [list POT $nkcl] [list CLA $ncla]]
if {$nmg > 0} { set ionlist [linsert $ionlist 1 [list MG $nmg]] }

for {set r 1} {$r <= $nrep} {incr r} {
    set seed [expr {1000*$r + 7}]
    file mkdir $cond/rep$r
    autoionize -psf $cond/solvated.psf -pdb $cond/solvated.pdb \
        -o $cond/rep$r/korb_ds1 -nions $ionlist -from 5 -between 5 -seed $seed
    mol new $cond/rep$r/korb_ds1.psf
    mol addfile $cond/rep$r/korb_ds1.pdb
    set a [atomselect top all]
    set q 0
    foreach c [$a get charge] { set q [expr {$q + $c}] }
    puts "CHECK rep$r seed $seed : [$a num] atoms, net charge [format %.4f $q]"
    mol delete all
}
quit
