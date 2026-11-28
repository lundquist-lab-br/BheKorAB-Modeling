# KorB DS1 dimer, no DNA - strided v4 replicas, 25 Nov 2026.
# Source from anywhere:   vmd -e /path/to/load_all.tcl    or   source load_all.tcl
#
# NO RE-WRAPPING AND NO RMSD FITTING are applied, deliberately.  The frames are
# exactly as NAMD wrote them under "wrapAll on", so the two chains sit in
# whichever periodic images they were wrapped into and the solute's approach to
# its own image is visible and measurable.  Fitting would rotate frames out of
# the lattice frame and make periodic self-contact distances read far too
# large, so do not add a fit to this session.
#
# Consequence to expect: the dimer will LOOK split in most frames, the two
# chain centroids sitting 36 to 115 A apart.  That is the wrap, not the
# physics.  Use `pbc box` (on by default below) to see the cell edges.
#
# Six replicas, all at 143.50 ns, 718 frames each, t = 0.1 + 0.2*i ns.
# Selection in these files is "protein or nucleic or segid ION", 3104 atoms
# (KCl) and 3119 atoms (KCl+Mg).  Each replica has its own independently
# seeded ion placement; the per-condition psf is shared because the protein and
# ion composition is identical across the three (POT 26 / CLA 30 for KCl,
# POT 26 / CLA 40 for KCl+Mg, same order in every psf).

set here [file dirname [file normalize [info script]]]
if {$here eq ""} { set here [pwd] }

package require pbctools

array set DS1MOL {}

proc ds1load {psf dcd name} {
    global here DS1MOL
    if {![file exists $here/$psf] || ![file exists $here/$dcd]} {
        puts "SKIP $name (missing $psf or $dcd)"
        return -1
    }
    set m [mol new $here/$psf type psf waitfor all]
    mol addfile $here/$dcd type dcd waitfor all molid $m
    mol rename $m $name
    mol modselect 0 $m "protein"
    mol modstyle  0 $m NewCartoon
    mol modcolor  0 $m Chain
    mol addrep $m
    mol modselect 1 $m "segid ION"
    mol modstyle  1 $m VDW 0.4 12
    mol modcolor  1 $m Name
    # the hinge region, where KCl+Mg rep1 chain A breaks
    mol addrep $m
    mol modselect 2 $m "protein and resid 20 to 24 and not hydrogen"
    mol modstyle  2 $m Licorice 0.2 12 12
    mol modcolor  2 $m ColorID 1
    pbc box -molid $m -center origin -color gray -width 1
    set DS1MOL($name) $m
    puts [format "loaded %-22s molid %-3s %s frames" $name $m [molinfo $m get numframes]]
    return $m
}

foreach {psf dcd name} {
    ds1_v4_kcl50_nowat.psf ds1_v4_kcl50_r1_prod.dcd kcl50_rep1
    ds1_v4_kcl50_nowat.psf ds1_v4_kcl50_r2_prod.dcd kcl50_rep2
    ds1_v4_kcl50_nowat.psf ds1_v4_kcl50_r3_prod.dcd kcl50_rep3
    ds1_v4_mg10_nowat.psf  ds1_v4_mg10_r1_prod.dcd  mg10_rep1
    ds1_v4_mg10_nowat.psf  ds1_v4_mg10_r2_prod.dcd  mg10_rep2
    ds1_v4_mg10_nowat.psf  ds1_v4_mg10_r3_prod.dcd  mg10_rep3
} { ds1load $psf $dcd $name }

# ---------------------------------------------------------------------------
# Closest approach of the solute to its own periodic image, from pbcheck.py
# (26 neighbour cells, 12 A cutoff).  Only mg10_rep1 ever breaks 12 A, and only
# late, between 113 and 124 ns, i.e. AFTER its chain A hinge at 8.7 ns.
#   name        min(A)  frame  t(ns)   shift     contact
#   kcl50_rep1   19.04     14    2.9   0,0,-1    PROB:ASP4:OD1  / PROA:GLU85:OE2
#   kcl50_rep2   17.38    304   60.9  -1,0,0     PROB:ARG68:NH1 / PROA:TRP60:NE1
#   kcl50_rep3   21.85     72   14.5   0,0,-1    PROA:LYS31:NZ  / PROA:TYR81:OH
#   mg10_rep1     8.04    620  124.1   0,0,-1    PROB:GLU8:OE2  / PROA:TYR81:OH
#   mg10_rep2    19.45     25    5.1   0,0,-1    PROA:LYS31:NZ  / PROA:TYR81:OH
#   mg10_rep3    14.63     59   11.9   0,0,-1    PROB:GLN26:NE2 / PROB:GLU78:OE2
# mg10_rep1 frames under 12 A: 565 604 605 613 618 619 620 621
array set DS1WORST {
    kcl50_rep1 14  kcl50_rep2 304  kcl50_rep3 72
    mg10_rep1  620 mg10_rep2 25    mg10_rep3 59
}
set DS1UNDER12 {565 604 605 613 618 619 620 621}

# pbcbad <name> - show that replica alone at its closest periodic approach,
# with the periodic images drawn so the contact is visible.
proc pbcbad {{name mg10_rep1}} {
    global DS1MOL DS1WORST
    if {![info exists DS1MOL($name)]} { puts "unknown replica: $name"; return }
    set m $DS1MOL($name)
    foreach i [molinfo list] { mol off $i }
    mol on $m ; mol top $m
    animate goto $DS1WORST($name)
    pbc box -molid $m -center origin -color red -width 2
    puts "$name at frame $DS1WORST($name) (t = [format %.1f [expr {0.1+0.2*$DS1WORST($name)}]] ns)"
    puts "to see the offending neighbour copy, draw the shifted image with pbc box -shiftcenter"
}

# pbcnext - step through the mg10_rep1 frames that fall under 12 A
proc pbcnext {} {
    global DS1MOL DS1UNDER12 ds1_pbcidx
    if {![info exists DS1MOL(mg10_rep1)]} { puts "mg10_rep1 is not loaded"; return }
    if {![info exists ds1_pbcidx]} { set ds1_pbcidx 0 }
    set m $DS1MOL(mg10_rep1)
    foreach i [molinfo list] { mol off $i }
    mol on $m ; mol top $m
    set f [lindex $DS1UNDER12 $ds1_pbcidx]
    animate goto $f
    puts "mg10_rep1 frame $f (t = [format %.1f [expr {0.1+0.2*$f}]] ns), [expr {$ds1_pbcidx+1}] of [llength $DS1UNDER12]"
    set ds1_pbcidx [expr {($ds1_pbcidx+1) % [llength $DS1UNDER12]}]
}

puts ""
puts "No wrapping and no fitting applied - chains sit in their written images on purpose."
puts "  pbcbad <replica>   jump to that replica's closest approach to its own image"
puts "  pbcnext            step through the 8 mg10_rep1 frames under 12 A"
puts "replicas: [lsort [array names DS1MOL]]"
