# Minimum heavy-atom distance between the solute and its 26 nearest
# periodic images, for the molecule given by $molid.
# Usage:  source pbc_frames.tcl ; pbc_scan <molid>
# Requires a DCD with unit-cell info (all the *_w.dcd files have it).
proc pbc_scan {molid {cut 12.0}} {
    set sel [atomselect $molid "(protein or nucleic) and not hydrogen"]
    set img [atomselect $molid "(protein or nucleic) and not hydrogen"]
    set n [molinfo $molid get numframes]
    for {set f 0} {$f < $n} {incr f} {
        $sel frame $f ; $sel update
        $img frame $f ; $img update
        lassign [molinfo $molid get {a b c}] La Lb Lc
        set base [$sel get {x y z}]
        set best 1e9 ; set bestv {}
        foreach i {-1 0 1} {
          foreach j {-1 0 1} {
            foreach k {-1 0 1} {
              if {$i==0 && $j==0 && $k==0} continue
              set dx [expr {$i*$La}] ; set dy [expr {$j*$Lb}] ; set dz [expr {$k*$Lc}]
              $img set {x y z} $base
              $img moveby [list $dx $dy $dz]
              set pairs [measure contacts $cut $sel $img]
              foreach a [lindex $pairs 0] b [lindex $pairs 1] {
                  set d [veclength [vecsub [lindex [$sel get {x y z}] \
                        [lsearch [$sel get index] $a]] \
                        [lindex [$img get {x y z}] [lsearch [$img get index] $b]]]]
                  if {$d < $best} { set best $d ; set bestv [list $i $j $k $a $b] }
              }
            }
          }
        }
        $img set {x y z} $base
        if {$best < 1e8} {
            puts [format "frame %4d  min %.2f A  shift %s" $f $best $bestv]
        } else {
            puts [format "frame %4d  min > %.1f A" $f $cut]
        }
    }
    $sel delete ; $img delete
}
