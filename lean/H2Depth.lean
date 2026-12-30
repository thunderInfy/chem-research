import H2Depth.Concave
import H2Depth.Chord
import H2Depth.Table
import H2Depth.Temple

/-! The axioms behind every headline theorem, printed by the build. `propext`, `Classical.choice` and `Quot.sound` are those of Lean
and Mathlib. `sorryAx` or `Lean.ofReduceBool` (from `native_decide`) must not appear. -/

#print axioms H2Depth.concaveOn_iInf_affine
#print axioms H2Depth.concaveOn_sq_mul_energy
#print axioms H2Depth.chord_le
#print axioms H2Depth.chordMin_isLeast
#print axioms H2Depth.table_chordsAbove
#print axioms H2Depth.table_sharp
#print axioms H2Depth.lower_bound_of_table
#print axioms H2Depth.lower_bound_of_energy
#print axioms H2Depth.depth_le
#print axioms H2Depth.example_hypotheses
#print axioms H2Depth.temple_weaker_repulsion
#print axioms H2Depth.temple_example
