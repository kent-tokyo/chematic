# Stereo that a 2D drawing cannot carry

Some configurations are not recovered from a 2D drawing. chematic leaves them
unspecified rather than guessing. Both cases below are from the CIP Validation
Suite.

- **Nearly overlapping bonds (VS254, a hexachlorocyclohexane).** Two bonds at a
  stereocentre are drawn about one degree apart, so which lies on which side is
  not reliable. The reader refuses the centre; RDKit loses it too. Spread the
  bonds in the drawing, or give the structure as SMILES or with 3D coordinates.
- **E/Z in a bicyclic macrocycle (VS293).** No layout chematic produces can show
  all of the ring double bonds' configurations, so writing a drawing loses some
  of them. RDKit cannot draw it unambiguously either. Keep such molecules as
  SMILES, or with 3D coordinates.
