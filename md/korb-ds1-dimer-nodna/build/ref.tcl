# graded restraint reference + exact cell report
foreach c {kcl50 kcl50_mg10} {
  for {set r 1} {$r <= 8} {incr r} {
    set d $c/rep$r
    mol new $d/korb_ds1.psf; mol addfile $d/korb_ds1.pdb
    set all [atomselect top all]
    $all set beta 0
    [atomselect top "protein and not hydrogen"] set beta 0.2
    [atomselect top "protein and name N CA C O OT1 OT2"] set beta 1.0
    $all writepdb $d/restraints_graded.ref
    if {$r == 1} {
      set mm [measure minmax $all]
      set lo [lindex $mm 0]; set hi [lindex $mm 1]
      puts "CELL $c [format {%.3f %.3f %.3f} {*}[vecsub $hi $lo]] ORIGIN [format {%.3f %.3f %.3f} {*}[vecscale 0.5 [vecadd $lo $hi]]]"
      puts "NBB $c [[atomselect top {protein and name N CA C O OT1 OT2}] num] NHEAVY [[atomselect top {protein and not hydrogen}] num]"
    }
    mol delete all
  }
}
quit
