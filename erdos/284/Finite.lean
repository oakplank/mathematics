import Mathlib.Tactic.NormNum

namespace Erdos284.Finite

/-- Replace 22,23 in the 41-term direct22 expansion with six unused denominators. -/
theorem exchange : (1:ℚ)/22 + 1/23 =
    1/37 + 1/55 + 1/60 + 1/66 + 1/84 + 1/982905 := by decide +kernel

def witness45 : List ℕ :=
  [24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,
   44,45,46,47,48,49,50,51,52,53,54,55,56,58,59,60,62,66,69,70,
   84,982905,6128628,456571014807600,21262333689208735200]

theorem witness45_valid : witness45.length = 45 ∧ witness45.head? = some 24 ∧
    witness45.Pairwise (· < ·) ∧
    (witness45.map (fun d : Nat => (1 : ℚ)/d)).sum = 1 := by decide +kernel

theorem tail11_43 : ((List.range' 24 32 ++ List.range' 75 11).map
    (fun d : Nat => (1 : ℚ)/d)).sum < 1 := by decide +kernel

theorem tail12_45 : ((List.range' 25 33 ++ List.range' 79 12).map
    (fun d : Nat => (1 : ℚ)/d)).sum < 1 := by decide +kernel

#print axioms exchange
#print axioms witness45_valid
#print axioms tail11_43
#print axioms tail12_45

end Erdos284.Finite
