# load_all.tcl - KorA dimer on the 20-bp kor box, strided 23 Nov 2026.
# Source from inside this folder:  vmd -e load_all.tcl
#
# Each replica is loaded as its own molecule: equilibration first, then
# production, so the frame axis runs continuously through both stages.
# Every frame is least-squares fitted onto frame 0 of its own molecule using
# "nucleic and name P", the convention used for the DNA-containing KorB systems.
#
# Time axis:  equilibration frames t = 0.01 + 0.1*i ns (41 frames, 4.04 ns)
#             production  frames t = 0.1  + 0.1*i ns
# Replicas are INDEPENDENT: separate ion placement (autoionize seeds
# 20112026 / 20112027 / 20112028) and separate equilibration ladders.

foreach r {1 2 3} {
    set m [mol new kora_rep${r}_nowat.psf type psf waitfor all]
    mol addfile kora_rep${r}_eq.dcd   type dcd waitfor all molid $m
    mol addfile kora_rep${r}_prod.dcd type dcd waitfor all molid $m
    mol rename $m "KorA rep$r"

    set ref [atomselect $m "nucleic and name P" frame 0]
    set sel [atomselect $m "nucleic and name P"]
    set all [atomselect $m all]
    set n [molinfo $m get numframes]
    for {set i 1} {$i < $n} {incr i} {
        $sel frame $i ; $all frame $i
        $all move [measure fit $sel $ref]
    }
    $ref delete ; $sel delete ; $all delete

    mol delrep 0 $m
    mol representation NewCartoon
    mol selection "protein"
    mol color Chain
    mol addrep $m
    mol representation NewCartoon
    mol selection "nucleic"
    mol color ColorID 6
    mol addrep $m
    # the Asp60 pair at the twofold, plus the flanking Lys62
    mol representation Licorice 0.2 12 12
    mol selection "protein and resid 60 62 and not hydrogen"
    mol color Name
    mol addrep $m
    puts "loaded KorA rep$r: $n frames"
}
puts "done"
