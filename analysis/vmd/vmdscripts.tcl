# sibling file in this directory
source [file join [file dirname [file normalize [info script]]] korb_reps.tcl]

# align: least-squares fit every frame of a molecule onto a reference frame
# using protein CA atoms, applying the transform to ALL atoms so that only the
# protein's internal motion remains visible.  Self-contained: it does not need
# korb_reps.tcl.  Pass "all" as molid to loop over every loaded molecule.
#
#   align                      ;# top molecule, frame 0, protein and name CA
#   align all                  ;# every loaded molecule
#   align 0 10                 ;# molecule 0, reference frame 10
#   align top 0 "protein and name CA and resid 1 to 48"
#
# Returns the list of per-frame RMSDs of the fit selection after the fit.
proc align {{molid top} {refframe 0} {fitsel "protein and name CA"}} {
    if {$molid eq "all"} {
        foreach m [molinfo list] { align $m $refframe $fitsel }
        return
    }
    if {$molid eq "top"} {
        if {[molinfo num] == 0} { puts "align: no molecule loaded"; return }
        set molid [molinfo top]
    }
    set nf [molinfo $molid get numframes]
    if {$nf < 1} { puts "align: molecule $molid has no frames"; return }
    if {$refframe < 0 || $refframe >= $nf} {
        puts "align: reference frame $refframe out of range (0 to [expr {$nf-1}])"
        return
    }

    set ref [atomselect $molid $fitsel frame $refframe]
    if {[$ref num] == 0} {
        puts "align: selection \"$fitsel\" matched 0 atoms in molecule $molid"
        $ref delete
        return
    }
    set sel [atomselect $molid $fitsel]
    set all [atomselect $molid "all"]

    set rmsds {}
    for {set f 0} {$f < $nf} {incr f} {
        $sel frame $f
        $all frame $f
        $all move [measure fit $sel $ref]
        lappend rmsds [measure rmsd $sel $ref]
    }

    set n [llength $rmsds]
    set sum 0.0 ; set mx 0.0
    foreach r $rmsds { set sum [expr {$sum + $r}] ; if {$r > $mx} { set mx $r } }
    puts [format "align: mol %s (%s), %d frames fitted on \"%s\" (%d atoms), ref frame %d" \
          $molid [molinfo $molid get name] $n $fitsel [$ref num] $refframe]
    puts [format "       RMSD after fit: mean %.2f A, max %.2f A" [expr {$sum/$n}] $mx]

    $ref delete ; $sel delete ; $all delete
    return $rmsds
}

puts "### loaded ~/scripts/vmdscripts.tcl"
