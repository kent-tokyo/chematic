import Challenges.Statements

/-!
Each proved main theorem must have exactly the frozen statement in
`Challenges/Statements.lean`. A weakened or changed theorem fails here.
-/

namespace Challenges.Kekule.Check

theorem checkKekule_iff : Challenges.Kekule.checkKekule_iff := _root_.Kekule.checkKekule_iff
theorem search_none_iff : Challenges.Kekule.search_none_iff := _root_.Kekule.search_none_iff

end Challenges.Kekule.Check
