# Watson-Crick restraints on the two TERMINAL base pairs of the 40 bp duplex.
#
# The duplex is the kor box with 10 bp of native trw flank each side, so a
# frayed terminus does not open the operator itself, but fraying propagates
# inward and this project restrains the termini in every DNA system.  The
# unrestrained KorA + DNA run (job 11757466) frayed bp1 to bp2 in all three
# replicas within 23 ns, which is why both stages carry these.
#
# Both terminal pairs are A-T here: DNAA:1 ADE with DNAB:40 THY, and
# DNAA:40 THY with DNAB:1 ADE.  Reference distances are the project's:
#   N1(A)...N3(T) 2.82 A  and  N6(A)...O4(T) 2.95 A,  k = 5 kcal/mol/A^2.
# bp2 through bp39 are completely free, so minor-groove width and any
# protein-induced deformation stay observables.
#
# NAMD extraBonds files take 0-BASED atom indices, which is what VMD's
# [atomselect ... get index] returns, so no conversion is applied.
set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_dimer_trw40
mol new $B/korab_trw40.psf type psf waitfor all
mol addfile $B/korab_trw40.pdb type pdb waitfor all

set K 5.0
set pairs {
    {DNAA 1  N1 DNAB 40 N3 2.82}
    {DNAA 1  N6 DNAB 40 O4 2.95}
    {DNAA 40 N3 DNAB 1  N1 2.82}
    {DNAA 40 O4 DNAB 1  N6 2.95}
}
set fh [open $B/terminal_bp.txt w]
puts $fh "# Terminal base-pair Watson-Crick restraints, KorAB dimer on the 40 bp trw operator."
puts $fh "# bp1 = DNAA:1 (ADE) with DNAB:40 (THY); bp40 = DNAA:40 (THY) with DNAB:1 (ADE)."
puts $fh "# N1(A)...N3(T) 2.82 A and N6(A)...O4(T) 2.95 A, k = 5 kcal/mol/A^2."
puts $fh "# 0-based atom indices, taken from korab_trw40.psf."
foreach p $pairs {
    lassign $p s1 r1 a1 s2 r2 a2 r0
    set x [atomselect top "segname $s1 and resid $r1 and name $a1"]
    set y [atomselect top "segname $s2 and resid $r2 and name $a2"]
    if {[$x num] != 1 || [$y num] != 1} { puts "ERROR: selection failed for $p" ; exit 1 }
    set i [lindex [$x get index] 0] ; set j [lindex [$y get index] 0]
    set d [veclength [vecsub [lindex [$x get {x y z}] 0] [lindex [$y get {x y z}] 0]]]
    puts $fh [format "bond %d %d %.1f %.2f" $i $j $K $r0]
    puts [format "RESTRAINT %s:%s %-2s -- %s:%s %-2s  idx %6d %6d  observed %.2f A  r0 %.2f A" \
          $s1 $r1 $a1 $s2 $r2 $a2 $i $j $d $r0]
    $x delete ; $y delete
}
close $fh
puts "VALIDATION:"
set fh [open $B/terminal_bp.txt r]
while {[gets $fh line] >= 0} {
    if {![string match "bond*" $line]} { continue }
    lassign $line _ i j k r0
    set a [atomselect top "index $i"] ; set b [atomselect top "index $j"]
    set d [veclength [vecsub [lindex [$a get {x y z}] 0] [lindex [$b get {x y z}] 0]]]
    puts [format "CHECK idx %6d = %s %s %s %-2s | idx %6d = %s %s %s %-2s | d %.2f r0 %.2f dev %+.2f" \
          $i [$a get segname] [$a get resname] [$a get resid] [$a get name] \
          $j [$b get segname] [$b get resname] [$b get resid] [$b get name] $d $r0 [expr {$d-$r0}]]
    $a delete ; $b delete
}
close $fh
puts "EXTRABONDS_OK"
quit
