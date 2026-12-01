Figure F panel B views as VMD states
====================================

One file per panel of Figure F, panel B.  Each loads the whole tetramer with its
DNA at the frame shown in the figure, builds exactly the representations the
figure uses, and sets the camera to the view in the figure.

  tetk_C_cisrep1.vmd       same-face model, replica 1, protomer C at 45 degrees
  tetk_CD_cisrep2.vmd      same-face model, replica 2, protomers C and D at 58 and 62 degrees
  tetk_B_straddlerep2.vmd  alternating-face model, replica 2, protomer B at 60 degrees
  tetk_D_straddlerep3.vmd  alternating-face model, replica 3, protomer D at 79 degrees

The protomer under discussion keeps its Figure A colour; the other protomers and
the DNA are paled.  The coordinates in each .pdb are already rotated so that the
view runs down the normal to that protomer's bend plane, which is why the camera
in the state is square on to the structure.

To adjust one
-------------
1. Keep the .pdb files in this folder, next to the .vmd files.
2. Start VMD from this folder, either with
     vmd -e tetk_C_cisrep1.vmd
   or by opening VMD here and using File > Load Visualization State.
   Only one -e argument is honoured, so load one state per session.
3. Rotate, zoom and pan until the view is what you want.  Changes to
   representations, colours and materials are kept as well.
4. File > Save Visualization State, to any name, and send the file back.

What is read from the file
--------------------------
Camera: the rotation, the point at the centre of the panel, and the zoom, which
sets how much of the structure the panel covers.  The rest of the state is used
as it stands, because the render sources the file itself.

Keep the projection Orthographic.  All four panels are drawn at one scale, so a
zoom change in one of them breaks that unless the others change to match; say so
if that is what you want.

A note on secondary structure
-----------------------------
Each state assigns the secondary structure explicitly, taken from STRIDE on the
equilibrated tetramer, rather than letting VMD run STRIDE on the frame.  If you
would rather see STRIDE's own assignment for the frame, delete the block of
atomselect lines near the top and type  mol ssrecalc top.
