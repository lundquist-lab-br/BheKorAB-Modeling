# Flat-bottom orientational wall on the DNA long axis, 5 degrees.
#
# The cell is oriented and rectangular (158 x 104 x 78 A) because the
# solute is a rod, 127 x 68 x 42 A.  That cell gives >12 A clearance on
# every axis only while the assembly stays close to its starting
# orientation, so global tumbling is walled off.  Internal coordinates
# are NOT biased: the colvar is the tilt of the DNA phosphorus atoms as
# a rigid group about the box x axis.
#
# ZERO force below 5 degrees (cos > 0.99619).  Beyond it, k = 5000 on
# cos(tilt) gives about 0.5 kT at 10 degrees, 3.8 kT at 15 and 13 kT at
# 20 (303 K), so ordinary libration is untouched and tumbling is not.
set B /scratch/unifesp/dmpi/karl.lundquist/BheKorB/korab_dimer_trw40
mol new $B/korab_trw40.psf type psf waitfor all
mol addfile $B/korab_trw40.pdb type pdb waitfor all
set sel [atomselect top "segname DNAA DNAB and name P"]
set idx {}
foreach i [$sel get index] { lappend idx [expr {$i + 1}] }   ;# colvars uses 1-based atomNumbers
set f [open $B/orient.colvars w]
puts $f "# Flat-bottom orientational wall, DNA long axis vs box x, 5 degrees."
puts $f "# Biases only GLOBAL tumbling; internal coordinates are unbiased."
puts $f "colvarsTrajFrequency 5000"
puts $f "colvarsRestartFrequency 50000"
puts $f "colvar {"
puts $f "    name tiltX"
puts $f "    tilt {"
puts $f "        axis ( 1.0, 0.0, 0.0 )"
puts $f "        atoms {"
puts $f "            atomNumbers { $idx }"
puts $f "        }"
puts $f "        refPositionsFile $B/korab_trw40.pdb"
puts $f "    }"
puts $f "}"
puts $f "harmonicWalls {"
puts $f "    colvars tiltX"
puts $f "    lowerWalls 0.99619"
puts $f "    lowerWallConstant 5000.0"
puts $f "}"
close $f
puts "COLVARS written, nP = [$sel num]"
$sel delete
quit
