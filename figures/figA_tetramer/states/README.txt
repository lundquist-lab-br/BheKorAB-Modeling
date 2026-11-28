Figure A panel views as VMD states
==================================

One file per panel of Figure A.  Each loads the tetramer, builds exactly the
representations the figure uses, and sets the camera to the view currently in
the figure.

  overview.vmd   whole tetramer on the DNA (panel A)
  DS2.vmd        DS2 interface, protomers A-B
  DS1.vmd        DS1 interface, protomers B-C
  RGR.vmd        AT-hook-like motif of protomer C
  DS2_90.vmd     DS2 interface rotated 90 degrees about the DNA axis
  RGR_90.vmd     AT-hook-like motif looking into the minor groove

To adjust one
-------------
1. Keep korb_cis_eq_end.pdb in this folder.
2. Open VMD and use File > Load Visualization State, or start it with
   vmd -e DS2.vmd
3. Rotate, zoom and pan until the view is what you want.  Representation,
   colour and material changes are fine too.
4. File > Save Visualization State, to any name, and send the file back.

What is read from the file
--------------------------
Camera: rotation, the point at the centre of the panel, and the zoom, which
sets how much of the structure the panel covers.  Everything the state records
about representations, colours and materials is used as well, because the
render sources the state itself.

Two things are not taken from the state.  The panel shape stays as it is now,
so zooming changes how much is in view rather than the proportions of the box;
to change a panel's proportions put a line like

  # aspect 3:2

anywhere in the saved file.  And the residue labels come from the figure script,
so a request for a different set of labelled residues has to be said in words.

The projection must stay Orthographic.  Labels are placed by projecting atom
positions onto the panel, which only holds for a parallel projection, so a
state saved in Perspective is ignored.
