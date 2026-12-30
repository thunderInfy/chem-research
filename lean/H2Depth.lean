import H2Depth.Concave
import H2Depth.Chord
import H2Depth.Table
import H2Depth.Temple
import H2Depth.Hydrogen
import H2Depth.Localise
import H2Depth.TwoElectrons
import H2Depth.Trial
import H2Depth.Scaling
import H2Depth.Helium
import H2Depth.Density
import H2Depth.GroundState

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
#print axioms H2Depth.integrable_coulomb
#print axioms H2Depth.hydrogen
#print axioms H2Depth.one_electron
#print axioms H2Depth.first_electron
#print axioms H2Depth.two_electrons
#print axioms H2Depth.large_distance
#print axioms H2Depth.trial_bddBelow
#print axioms H2Depth.trial_large_distance
#print axioms H2Depth.trial_from_33
#print axioms H2Depth.trial_example
#print axioms H2Depth.kinetic_moved
#print axioms H2Depth.h2Energy_move
#print axioms H2Depth.energy_eq_iInf
#print axioms H2Depth.HeliumBound.scaled
#print axioms H2Depth.small_distance
#print axioms H2Depth.lower_bound_of_trial
#print axioms H2Depth.lower_bound_of_h2Energy
#print axioms H2Depth.heliumBound_neg_four
#print axioms H2Depth.exists_near
#print axioms H2Depth.CoulombLike.weak
#print axioms H2Depth.energy_le_H1
#print axioms H2Depth.H1_bddBelow
#print axioms H2Depth.E₀_eq_energy
#print axioms H2Depth.ground_state_lower_bound
#print axioms H2Depth.ground_state_lower_bound_of_points
