# graded restraint reference: backbone k-scale 1.0, other solute heavy atoms 0.2
mol new korb_straddle.psf type psf waitfor all
mol addfile korb_straddle.pdb type pdb waitfor all
set a [atomselect top all]; $a set beta 0; $a set occupancy 0
set side [atomselect top "(protein or nucleic) and noh"]; $side set beta 0.2
set bb [atomselect top "(protein and name N CA C O) or (nucleic and name P O1P O2P O5' C5' C4' C3' O3')"]
$bb set beta 1.0
puts "GRADED side [$side num] bb [$bb num]"
$a writepdb restraints_graded.ref
$a delete; $side delete; $bb delete
quit
