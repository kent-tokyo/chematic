import Challenges.Statements

/-!
Each proved main theorem must have exactly the frozen statement in
`Challenges/Statements.lean`. A weakened or changed theorem fails here.
-/

namespace Challenges.Sdf.Check

theorem records_flatten : Challenges.Sdf.records_flatten := @_root_.Sdf.records_flatten
theorem resume_eq : Challenges.Sdf.resume_eq := @_root_.Sdf.resume_eq

end Challenges.Sdf.Check
