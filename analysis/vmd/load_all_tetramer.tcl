# KorB strided trajectories, 20 Nov 2026 (v4 tetramer boxes, v3 DS1 dimer)
# The *_w.dcd files are already made whole and centred (MDAnalysis re-wrap:
# fragments unwrapped, every chain placed at the periodic image nearest the
# largest chain, solute centred, ions wrapped).  NO rmsd fitting is applied:
# fitting rotates a frame out of the lattice frame and makes periodic
# self-contact distances read far too large.
set here [file dirname [file normalize [info script]]]
proc loadrun {psf dcd name} {
    global here
    set m [mol new $here/$psf type psf waitfor all]
    mol addfile $here/$dcd type dcd waitfor all molid $m
    mol rename $m $name
    mol modselect 0 $m "protein" ; mol modstyle 0 $m NewCartoon ; mol modcolor 0 $m Chain
    mol addrep $m
    mol modselect 1 $m "nucleic" ; mol modstyle 1 $m NewCartoon ; mol modcolor 1 $m ColorID 6
    return $m
}
loadrun cis_nowat.psf      cis_eq_w.dcd   cis_eq
loadrun cis_nowat.psf      cis_rep1_w.dcd cis_rep1
loadrun cis_nowat.psf      cis_rep2_w.dcd cis_rep2
loadrun cis_nowat.psf      cis_rep3_w.dcd cis_rep3
loadrun straddle_nowat.psf str_eq_w.dcd   straddle_eq
loadrun straddle_nowat.psf str_rep1_w.dcd straddle_rep1
loadrun straddle_nowat.psf str_rep2_w.dcd straddle_rep2
loadrun straddle_nowat.psf str_rep3_w.dcd straddle_rep3
foreach {psf dcd name} {
    ds1_kcl50_nowat.psf ds1_kcl50_r1_prod_w.dcd ds1_kcl50_rep1
    ds1_mg10_nowat.psf  ds1_mg10_r1_prod_w.dcd  ds1_mg10_rep1
} {
    set m [mol new $here/$psf type psf waitfor all]
    mol addfile $here/$dcd type dcd waitfor all molid $m
    mol rename $m $name ; mol modstyle 0 $m NewCartoon ; mol modcolor 0 $m Chain
}
