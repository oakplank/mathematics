import Mathlib.Tactic.NormNum

namespace Erdos295.Cutoff23

def witness : List Nat :=
  [23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,
   44,45,46,47,48,49,50,51,52,53,54,55,56,58,59,62,69,70,4070,
   6128628,456571014807600,21262333689208735200]

theorem transfer : (1 : Rat) / 22 = 1 / 37 + 1 / 55 + 1 / 4070 := by decide +kernel

theorem upper : witness.length = 43 ∧ witness.head? = some 23 ∧
    witness.Pairwise (· < ·) ∧ (witness.map (fun d : Nat => (1 : Rat) / d)).sum = 1 := by
  decide +kernel

theorem atLeastThirteenAbove72 :
    ((List.range' 23 29 ++ List.range' 73 13).map (fun d : Nat => (1 : Rat) / d)).sum < 1 := by
  decide +kernel

#print axioms transfer
#print axioms upper
#print axioms atLeastThirteenAbove72

end Erdos295.Cutoff23
