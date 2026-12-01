Figure G panel B views as VMD states
====================================

One file per panel of Figure G, panel B: the isolated DS1 dimer without DNA.

  ds1_v4KClrep1.vmd     50 mM KCl, replica 1, protomer A at 12 degrees
  ds1_v4KClMgrep1.vmd   KCl + MgCl2, replica 1, protomer A at 144 degrees
  ds1_v4KClMgrep2.vmd   KCl + MgCl2, replica 2, protomer A at 46 degrees

Protomer A is blue and protomer B orange, as in Figure A.  The coordinates in
each .pdb are already rotated so that the view runs down the normal to protomer
A's bend plane, which is why the camera in the state is square on.

To adjust one
-------------
1. Keep the .pdb files in this folder, next to the .vmd files.
2. Start VMD from this folder, either with
     vmd -e ds1_v4KClMgrep1.vmd
   or by opening VMD here and using File > Load Visualization State.
   Only one -e argument is honoured, so load one state per session.
3. Rotate, zoom and pan until the view is what you want.
4. File > Save Visualization State, to any name, and send the file back.

Keep the projection Orthographic.  The three panels share one scale, so a zoom
change in one of them needs the same change in the others; say so if you want it.

Secondary structure is assigned explicitly, from STRIDE on the equilibrated
tetramer, rather than by running STRIDE on the frame.  To see STRIDE's own
assignment, delete the atomselect block and type  mol ssrecalc top.
