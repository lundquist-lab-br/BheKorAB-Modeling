# ===========================================================================
#  korb_inspect.tcl -- load and inspect the KorB tetramer + 40 bp DNA
#                      trajectories in VMD.
#
#  Usage:   vmd -e korb_inspect.tcl
#           (or, already inside VMD:  source /path/to/korb_inspect.tcl)
#
#  The script locates itself, works out whether it is sitting in the cis or
#  the straddling system, loads the strided trajectories and sets up
#  representations.  Analysis helpers are listed by  korb_help.
#
#  Trajectories here are STRIDED copies for inspection:
#      *_s5.dcd   production, 500 ps between frames
#      *_s10.dcd  equilibration, 100 ps between frames
#  Full-resolution 100 ps DCDs are on Santos Dumont.
# ===========================================================================

# ------------------------------------------------------------- locate ---
# `vmd -e script.tcl` leaves [info script] empty on some builds (seen with
# 1.9.4a57 on macOS), so fall back to the working directory and walk up
# until the system PSF turns up.  Everything lives in a proc so VMD's text
# console does not echo the result of each top-level command.
proc korb_init {} {
    global KORB
    catch {package require pbctools}

    set start ""
    catch {
        set s [info script]
        if {$s ne ""} { set start [file dirname [file normalize $s]] }
    }
    if {$start eq "" || $start eq "."} { set start [file normalize [pwd]] }
    set KORB(start) $start

    # system directory = nearest ancestor (or self) holding the psf
    set root ""
    set d $start
    for {set i 0} {$i < 4} {incr i} {
        if {[file exists [file join $d korb_cis.psf]] ||
            [file exists [file join $d korb_straddle.psf]]} { set root $d ; break }
        set up [file dirname $d]
        if {$up eq $d} break
        set d $up
    }
    if {$root eq ""} {
        error "korb_inspect: no korb_cis.psf / korb_straddle.psf in $start or its parents.\n  cd into the system folder or its traj_strided/ and retry."
    }
    set KORB(root) $root

    # trajectory directory = wherever the strided DCDs actually are
    set here ""
    foreach cand [list $start [file join $root traj_strided] [file join $root pkg] $root] {
        if {[llength [glob -nocomplain [file join $cand *_s*.dcd]]] ||
            [llength [glob -nocomplain [file join $cand rep* *_s*.dcd]]]} { set here $cand ; break }
    }
    if {$here eq ""} { set here $start }
    set KORB(here) $here

    if {[file exists [file join $root korb_cis.psf]]} {
        set KORB(sys) cis
        set KORB(psf) [file join $root korb_cis.psf]
        set KORB(tag) cis
    } else {
        set KORB(sys) straddle
        set KORB(psf) [file join $root korb_straddle.psf]
        set KORB(tag) str
    }
    # DS1/DS2 are NOT hard-coded: the cis system was relabelled on 13 Nov 2026
    # (old builds run B-A-C-D with DS1 = A-C, new ones A-B-C-D with DS1 = B-C),
    # so korb_topology works them out from the structure after loading.
    set KORB(ds1) {} ; set KORB(ds2) {}
    puts "korb_inspect: system   = $KORB(sys)"
    puts "              psf      = $KORB(psf)"
    puts "              traj dir = $KORB(here)"
    return
}

# ------------------------------------------------------------------ load ---
# korb_load ?what?   what = rep1 (default) | rep2 | rep3 | eq | all
proc korb_load {{what rep1}} {
    global KORB
    if {![info exists KORB(psf)]} { korb_init }
    foreach m [molinfo list] { mol delete $m }
    mol new $KORB(psf) type psf waitfor all
    set files {}
    if {$what eq "eq" || $what eq "all"} {
        set f [glob -nocomplain $KORB(here)/*_eq_s10.dcd]
        if {[llength $f]} { lappend files {*}$f }
    }
    foreach rep {rep1 rep2 rep3} {
        if {$what eq $rep || $what eq "all"} {
            set f [lsort [glob -nocomplain $KORB(here)/$rep/*_s5.dcd]]
            if {[llength $f]} { lappend files {*}$f }
        }
    }
    if {![llength $files]} { error "no DCDs matching '$what' under $KORB(here)" }
    foreach f $files {
        puts "  loading [file tail $f]"
        mol addfile $f type dcd waitfor all
    }
    puts "korb_load: [molinfo top get numframes] frames"
    korb_topology
    korb_wrap
    korb_reps
}


# ------------------------------------------------------- topology -------
# Identify DS1 and DS2 from the loaded structure rather than assuming a
# labelling.  DS1 is the N-terminal, self-complementary interface (contacting
# residues 1-24); DS2 uses residues 25-48.  Works for either chain ordering.
proc korb_topology {} {
    global KORB
    set ds1 {} ; set ds2 {}
    foreach p {{PROA PROB} {PROA PROC} {PROA PROD} {PROB PROC} {PROB PROD} {PROC PROD}} {
        set a [atomselect top "segname [lindex $p 0] and noh" frame 0]
        set b [atomselect top "segname [lindex $p 1] and noh" frame 0]
        set c [measure contacts 5.0 $a $b]
        set n [llength [lindex $c 0]]
        if {$n > 50} {
            set rs {}
            foreach i [lindex $c 0] { lappend rs [lindex [[atomselect top "index $i" frame 0] get resid] 0] }
            set rs [lsort -integer $rs]
            set med [lindex $rs [expr {[llength $rs]/2}]]
            if {$med < 24} { set ds1 $p } else { lappend ds2 $p }
        }
        $a delete ; $b delete
    }
    if {[llength $ds1] == 0} { error "korb_topology: no DS1 interface found" }
    set KORB(ds1) $ds1 ; set KORB(ds2) $ds2
    puts "korb_topology: DS1 = [join $ds1 -] ; DS2 = [join [lindex $ds2 0] -] and [join [lindex $ds2 1] -]"
    return
}

# --------------------------------------------------------- wrap and align ---
# Wrap whole molecules around the DNA, then least-squares fit every frame on
# the DNA phosphates so the complex sits still while you look at it.
proc korb_wrap {} {
    pbc wrap -compound fragment -center com -centersel "nucleic" -all
    set ref [atomselect top "nucleic and name P" frame 0]
    set sel [atomselect top "nucleic and name P"]
    set all [atomselect top all]
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        $sel frame $f ; $all frame $f
        $all move [measure fit $sel $ref]
    }
    $ref delete ; $sel delete ; $all delete
    puts "korb_wrap: wrapped on DNA centre of mass and aligned on DNA phosphates"
}

# -------------------------------------------------------- representations ---
proc korb_reps {} {
    mol delrep 0 top
    # 0  protein cartoon, one colour per chain
    mol representation NewCartoon 0.30 10.0 4.1 0
    mol color Segname
    mol selection "protein"
    mol material Opaque
    mol addrep top
    # 1  DNA
    mol representation NewCartoon 0.60 20.0 3.0 0
    mol color ColorID 6
    mol selection "nucleic"
    mol addrep top
    # 2  DNA bases, thin
    mol representation Licorice 0.15 12.0 12.0
    mol color Name
    mol selection "nucleic and not backbone"
    mol addrep top
    # 3  RGR motif R66-G67-R68 -- the DNA-reading element
    mol representation Licorice 0.30 12.0 12.0
    mol color ColorID 1
    mol selection "protein and resid 66 to 68 and noh"
    mol addrep top
    # 4  His39 (DS2 interface) and His52 (basic patch), both HSD in this build
    mol representation Licorice 0.25 12.0 12.0
    mol color ColorID 4
    mol selection "protein and resid 39 52 and noh"
    mol addrep top
    # 5  K+ in the condensed layer (dynamic)
    mol representation VDW 0.40 12.0
    mol color ColorID 0
    mol selection "name POT and within 5 of nucleic"
    mol addrep top
    mol selupdate 5 top on
    # 6  water, off by default
    mol representation Lines 1.0
    mol color ColorID 10
    mol selection "water and within 4 of (protein or nucleic)"
    mol addrep top
    mol selupdate 6 top on
    mol showrep top 6 off

    foreach r {0 1 2 3} { mol smoothrep top $r 2 }
    display projection Orthographic
    axes location Off
    color Display Background white
    display depthcue off
    puts "korb_reps: rep 5 = K+ shell (dynamic), rep 6 = nearby water (hidden; 'mol showrep top 6 on')"
}

# =========================================================================
#  Analysis helpers.  Each writes a whitespace-delimited .dat file next to
#  this script and prints a one-line summary.
# =========================================================================

# ---- RGR engagement.  The motif reads the MINOR GROOVE, so the primary
#      observable is contact with the minor-groove acceptors (purine N3,
#      pyrimidine O2), not the phosphate backbone.  Phosphate contacts are
#      reported too, as a separate column.
proc korb_rgr {{out rgr_dna.dat}} {
    global KORB
    set fh [open $KORB(here)/$out w]
    puts $fh "# frame, then per chain: n_minorgroove(3.5A)  n_phosphate(3.5A)  n_distinct_nt(4.5A)"
    puts $fh "# chains: PROA PROB PROC PROD ; minor-groove acceptors = ADE/GUA N3, CYT/THY O2"
    set mg   [atomselect top "(resname ADE GUA and name N3) or (resname CYT THY and name O2)"]
    set phos [atomselect top "nucleic and name O1P O2P"]
    foreach ch {PROA PROB PROC PROD} {
        set g($ch) [atomselect top "segname $ch and resid 66 68 and name NE NH1 NH2"]
    }
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        $mg frame $f ; $phos frame $f
        set line $f
        foreach ch {PROA PROB PROC PROD} {
            $g($ch) frame $f
            set c1 [measure contacts 3.5 $g($ch) $mg]
            set c2 [measure contacts 3.5 $g($ch) $phos]
            set near [atomselect top "nucleic and within 4.5 of (segname $ch and resid 66 68 and name NE NH1 NH2)" frame $f]
            set nres [llength [lsort -unique [$near get residue]]]
            $near delete
            append line " [llength [lindex $c1 0]] [llength [lindex $c2 0]] $nres"
        }
        puts $fh $line
    }
    close $fh
    foreach ch {PROA PROB PROC PROD} { $g($ch) delete }
    $mg delete ; $phos delete
    puts "korb_rgr: wrote $KORB(here)/$out"
}

# ---- oligomerisation interfaces: DS1 and the two DS2 contacts
proc korb_iface {{out interface_contacts.dat}} {
    global KORB
    set fh [open $KORB(here)/$out w]
    puts $fh "# system $KORB(sys)"
    puts $fh "# frame  DS1([join $KORB(ds1) -])  DS2([join [lindex $KORB(ds2) 0] -])  DS2([join [lindex $KORB(ds2) 1] -])"
    set pairs [list $KORB(ds1) {*}$KORB(ds2)]
    set i 0
    foreach p $pairs {
        set a($i) [atomselect top "segname [lindex $p 0] and noh"]
        set b($i) [atomselect top "segname [lindex $p 1] and noh"]
        incr i
    }
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        set line $f
        for {set j 0} {$j < 3} {incr j} {
            $a($j) frame $f ; $b($j) frame $f
            set c [measure contacts 4.0 $a($j) $b($j)]
            append line " [llength [lindex $c 0]]"
        }
        puts $fh $line
    }
    close $fh
    for {set j 0} {$j < 3} {incr j} { $a($j) delete ; $b($j) delete }
    puts "korb_iface: wrote $KORB(here)/$out  (DS1 = [join $KORB(ds1) -])"
}

# ---- oligomerisation helix: every i -> i+4 backbone H-bond, residues 2-36
#      (residues 37+ are not helical in any run -- do not read breaks there)
proc korb_helix {{chain PROA} {out ""}} {
    global KORB
    if {$out eq ""} { set out helix_hbonds_${chain}.dat }
    set fh [open $KORB(here)/$out w]
    puts $fh "# chain $chain : O(i)...N(i+4) distance, i = 2..36"
    puts $fh "# frame  d_2_6  d_3_7 ... d_36_40"
    set os {} ; set ns {}
    for {set i 2} {$i <= 36} {incr i} {
        lappend os [[atomselect top "segname $chain and resid $i and name O"] get index]
        lappend ns [[atomselect top "segname $chain and resid [expr {$i+4}] and name N"] get index]
    }
    set osel [atomselect top "index [join $os]"]
    set nsel [atomselect top "index [join $ns]"]
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        $osel frame $f ; $nsel frame $f
        set oc [$osel get {x y z}] ; set nc [$nsel get {x y z}]
        set line $f
        foreach o $oc nn $nc { append line [format " %.2f" [veclength [vecsub $o $nn]]] }
        puts $fh $line
    }
    close $fh
    $osel delete ; $nsel delete
    puts "korb_helix: wrote $KORB(here)/$out"
}

# ---- K+ condensed layer around the DNA
proc korb_ions {{out k_shell.dat}} {
    global KORB
    set fh [open $KORB(here)/$out w]
    puts $fh "# frame  n_POT_within_5A  n_POT_within_9A  n_CLA_within_9A"
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        set s1 [atomselect top "name POT and within 5 of nucleic" frame $f]
        set s2 [atomselect top "name POT and within 9 of nucleic" frame $f]
        set s3 [atomselect top "name CLA and within 9 of nucleic" frame $f]
        puts $fh "$f [$s1 num] [$s2 num] [$s3 num]"
        $s1 delete ; $s2 delete ; $s3 delete
    }
    close $fh
    puts "korb_ions: wrote $KORB(here)/$out"
}

# ---- RMSD.  Each group is superposed on ITSELF, which is what you want:
#      the tetramer has four mobile DBDs, so a global fit inflates every
#      number.  Interpretation: rigid domains + a large core value means the
#      assembly is flexing, not that anything has come apart.
proc korb_rmsd {{out rmsd.dat}} {
    global KORB
    set fh [open $KORB(here)/$out w]
    puts $fh "# each group superposed on itself; RMSD to frame 0, in Angstrom"
    puts $fh "# frame  core(CA 2-48 x4)  DNA_P  DBD_A  DBD_B  DBD_C  DBD_D"
    set defs {"name CA and resid 2 to 48" "nucleic and name P"}
    foreach ch {PROA PROB PROC PROD} { lappend defs "segname $ch and name CA and resid 62 to 89" }
    set i 0
    foreach d $defs {
        set ref($i) [atomselect top $d frame 0]
        set sel($i) [atomselect top $d]
        incr i
    }
    set ng $i
    set all [atomselect top all]
    set n [molinfo top get numframes]
    for {set f 0} {$f < $n} {incr f} {
        $all frame $f
        set saved [$all get {x y z}]
        set line $f
        for {set j 0} {$j < $ng} {incr j} {
            $sel($j) frame $f
            $all move [measure fit $sel($j) $ref($j)]
            append line [format " %.2f" [measure rmsd $sel($j) $ref($j)]]
            $all set {x y z} $saved
        }
        puts $fh $line
    }
    close $fh
    for {set j 0} {$j < $ng} {incr j} { $ref($j) delete ; $sel($j) delete }
    $all delete
    puts "korb_rmsd: wrote $KORB(here)/$out"
}

proc korb_all {} {
    korb_rmsd ; korb_iface ; korb_rgr ; korb_ions
    foreach ch {PROA PROB PROC PROD} { korb_helix $ch }
    puts "korb_all: done"
}

proc korb_help {} {
    global KORB
    puts ""
    puts "  korb_load ?rep1|rep2|rep3|eq|all?   load psf + strided DCDs (default rep1)"
    puts "  korb_wrap                           re-wrap on DNA and align (done by korb_load)"
    puts "  korb_reps                           rebuild representations"
    puts "  korb_rmsd  ?out?                    self-fitted RMSD: core, DNA, each DBD"
    puts "  korb_iface ?out?                    DS1 and DS2 contact counts"
    puts "  korb_rgr   ?out?                    RGR minor-groove / phosphate contacts + footprint"
    puts "  korb_helix ?chain? ?out?            O(i)..N(i+4) for residues 2-36 (chain PROA..PROD)"
    puts "  korb_ions  ?out?                    K+ / Cl- counts near the DNA"
    puts "  korb_all                            everything above"
    puts ""
    if {[llength $KORB(ds1)]} {
        puts "  system $KORB(sys);  DS1 = [join $KORB(ds1) -];  DS2 = [join [lindex $KORB(ds2) 0] -] and [join [lindex $KORB(ds2) 1] -]"
    } else {
        puts "  system $KORB(sys);  DS1/DS2 determined from the structure on korb_load"
    }
    puts "  frame spacing: 500 ps (production), 100 ps (equilibration)"
    puts ""
}

korb_init
korb_load rep1
korb_help
