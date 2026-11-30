import Mathlib.Tactic

namespace ThreeSteps

/-- The correction for three successive cutoffs. -/
theorem cubic (n : ℚ) (hn : 0 < n) :
    3 / (2 * n) + 3 / (2 * (n + 2)) =
      1 / n + 1 / (n + 1) + 1 / (n + 2) + 1 / (n * (n + 1) * (n + 2)) := by
  have h1 : 0 < n + 1 := by positivity
  have h2 : 0 < n + 2 := by positivity
  field_simp [ne_of_gt hn, ne_of_gt h1, ne_of_gt h2]
  ring

/-- The four tensor weights supply exactly 3/(2m). -/
theorem endpoint (m a b u v : ℚ)
    (hm : 0 < m) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) (hv : 0 < v) :
    let K := 2 * m * (a + b) * (u + v)
    1 / (K / (3*a*u)) + 1 / (K / (3*a*v)) +
      1 / (K / (3*b*u)) + 1 / (K / (3*b*v)) = 3 / (2*m) := by
  have hab : 0 < a + b := by positivity
  have huv : 0 < u + v := by positivity
  dsimp
  field_simp [ne_of_gt hm, ne_of_gt ha, ne_of_gt hb, ne_of_gt hu, ne_of_gt hv,
    ne_of_gt hab, ne_of_gt huv]
  ring

/-- Each double mark comes from a triple at its center. -/
theorem marks (a b c : Bool) :
    (a && b).toNat + (b && c).toNat ≤ b.toNat + (a && b && c).toNat := by
  cases a <;> cases b <;> cases c <;> decide

#print axioms cubic
#print axioms endpoint
#print axioms marks

end ThreeSteps
