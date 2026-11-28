# ---------------------------------------------------------------------------
# VMD startup configuration and standard representations for the KorB project.
# Hooked in from ~/.vmdrc with a single line:
#     source /path/to/BheKorAB-Modeling/analysis/vmd/korb_reps.tcl
# ---------------------------------------------------------------------------

# --- startup preferences ---------------------------------------------------
# Each is wrapped in catch{} so this file can also be sourced by batch scripts
# run as `vmd -dispdev text -e ...`, where the GUI commands do not exist.
catch {display projection Orthographic}
catch {axes location Off}
catch {menu tkcon on}          ;# Tk Console
catch {menu graphics on}       ;# Graphical Representations window

# --- korbreps --------------------------------------------------------------
#   protein        NewCartoon   coloured by Segname
#   nucleic        Licorice     coloured by Name
#   water and noh  Lines        coloured by Name
#   ions           VDW          coloured by Name
#
# Usage:  korbreps          (top molecule)
#         korbreps 2        (molecule id 2)
#         korbreps all      (every loaded molecule)
# ---------------------------------------------------------------------------
proc korbreps {{molid top}} {
    if {$molid eq "all"} {
        foreach m [molinfo list] { korbreps $m }
        return
    }
    if {$molid eq "top"} {
        if {[molinfo num] == 0} { puts "korbreps: no molecule loaded"; return }
        set molid [molinfo top]
    }

    # clear existing reps so repeat calls do not stack duplicates
    for {set i [expr {[molinfo $molid get numreps] - 1}]} {$i >= 0} {incr i -1} {
        mol delrep $i $molid
    }

    mol representation NewCartoon 0.300000 10.000000 4.100000 0
    mol color Segname
    mol selection {protein}
    mol material Opaque
    mol addrep $molid

    mol representation Licorice 0.300000 12.000000 12.000000
    mol color Name
    mol selection {nucleic}
    mol material Opaque
    mol addrep $molid

    mol representation Lines 1.000000
    mol color Name
    mol selection {water and noh}
    mol material Opaque
    mol addrep $molid

    mol representation VDW 1.000000 12.000000
    mol color Name
    mol selection {ions}
    mol material Opaque
    mol addrep $molid

    puts "korbreps: 4 representations applied to molecule $molid"
}

# --- korbcd ----------------------------------------------------------------
# Jump to a KorB project directory from the Tk console.
#
# Usage:  korbcd              project root
#         korbcd tet          BheKorB_tetramer_w_DNA
#         korbcd traj         latest strided trajectories (strided_16nov)
#         korbcd straddle     straddle_kcl
#         korbcd cis          cis_kcl_hsd
#         korbcd dimer        BheKorB_dimer
#         korbcd ds1          BheKorB_DS1_dimer_noDNA
#         korbcd boltz        boltz2results
#         korbcd papers       papers
#         korbcd list         show the shortcuts and whether each exists
# ---------------------------------------------------------------------------
# project data directory: $KORAB_DATA if set, else ~/KorAB
set ::KORB_ROOT [expr {[info exists ::env(KORAB_DATA)] ? $::env(KORAB_DATA) : [file join $::env(HOME) KorAB]}]

array set ::KORB_DIRS {
    root      ""
    tet       "BheKorB_tetramer_w_DNA"
    traj      "BheKorB_tetramer_w_DNA/strided_16nov"
    straddle  "BheKorB_tetramer_w_DNA/straddle_kcl"
    cis       "BheKorB_tetramer_w_DNA/cis_kcl_hsd"
    dimer     "BheKorB_dimer"
    ds1       "BheKorB_DS1_dimer_noDNA"
    boltz     "boltz2results"
    papers    "papers"
}

proc korbcd {{where root}} {
    if {$where eq "list"} {
        puts "KorB shortcuts (root = $::KORB_ROOT):"
        foreach k [lsort [array names ::KORB_DIRS]] {
            set full [file join $::KORB_ROOT $::KORB_DIRS($k)]
            puts [format "  %-9s %-46s %s" $k $::KORB_DIRS($k) \
                  [expr {[file isdirectory $full] ? "" : "(missing)"}]]
        }
        return
    }
    if {![info exists ::KORB_DIRS($where)]} {
        puts "korbcd: unknown shortcut \"$where\".  Try: korbcd list"
        return
    }
    set target [file join $::KORB_ROOT $::KORB_DIRS($where)]
    if {![file isdirectory $target]} {
        puts "korbcd: $target does not exist"
        return
    }
    cd $target
    puts "[pwd]"
}

# --- korbalign -------------------------------------------------------------
# Least-squares align every frame onto a reference frame using the DNA only,
# then apply that transform to all atoms. Prints the RMSD of the fit selection.
#
# Usage:  korbalign                       top molecule, DNA backbone, ref frame 0
#         korbalign 2                     molecule id 2
#         korbalign all                   every loaded molecule
#         korbalign top "nucleic and name P" 0
# ---------------------------------------------------------------------------
proc korbalign {{molid top} {fitsel "nucleic and backbone"} {refframe 0}} {
    if {$molid eq "all"} {
        foreach m [molinfo list] { korbalign $m $fitsel $refframe }
        return
    }
    if {$molid eq "top"} {
        if {[molinfo num] == 0} { puts "korbalign: no molecule loaded"; return }
        set molid [molinfo top]
    }
    set nf [molinfo $molid get numframes]
    if {$nf < 1} { puts "korbalign: molecule $molid has no frames"; return }

    set ref [atomselect $molid $fitsel frame $refframe]
    if {[$ref num] == 0} {
        puts "korbalign: selection \"$fitsel\" matched 0 atoms in molecule $molid"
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
    puts [format "korbalign: mol %s (%s), %d frames fitted on \"%s\" (%d atoms), ref frame %d" \
          $molid [molinfo $molid get name] $n $fitsel [$ref num] $refframe]
    puts [format "           RMSD after fit: mean %.2f A, max %.2f A" [expr {$sum/$n}] $mx]

    $ref delete ; $sel delete ; $all delete
    return $rmsds
}
