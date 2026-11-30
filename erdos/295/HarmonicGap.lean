import Mathlib.Tactic

namespace Erdos295.HarmonicGap

/-- The signed distortion of a positive ratio. -/
noncomputable def distortion (K t : ℝ) := K * (t - t⁻¹)

/-- Eliminating the two ratios gives a polynomial identity on three
distortions. This is used for the integer determinants of three cutoffs. -/
theorem triple_identity (K t u : ℝ) (ht : t ≠ 0) (hu : u ≠ 0) :
    let x := distortion K t
    let y := distortion K u
    let z := distortion K (t*u)
    K^2 * ((z^2-x^2-y^2)^2 - 4*x^2*y^2) = x^2*y^2*z^2 := by
  dsimp [distortion]
  field_simp
  ring

/-- Clearing the exponential expression for K produces a polynomial of
degree at most four, with exactly the asserted normalization. -/
theorem quartic_identity (A C x : ℝ) (hx : x ≠ 0) :
    A*(x^2-1)^2 - 144*C*x^2 =
      144*x^2 * (((x-x⁻¹)/12)^2*A-C) := by
  field_simp
  ring

/-- A convergent whose next denominator exceeds Q covers every candidate
in [Q,2Q) with normalized error below 16, including unreduced fractions.
Values here are real casts of the integer numerators and denominators. -/
theorem determinant_window (x m n A B Q : ℝ) (hQ : 0 < Q)
    (hn : 0 ≤ n) (hnQ : n < 2*Q) (hB : 0 ≤ B) (hBQ : B ≤ Q)
    (hp : |m - n*x| < 16/Q) (hc : |B*x - A| < 1/Q) :
    |m*B-n*A| < 18 := by
  have h₁ : |m - n*x| * Q < 16 := (lt_div_iff₀ hQ).mp hp
  have h₂ : |B*x-A| * Q < 1 := (lt_div_iff₀ hQ).mp hc
  calc
    |m*B-n*A| = |B*(m-n*x) + n*(B*x-A)| := by congr 1; ring
    _ ≤ |B*(m-n*x)| + |n*(B*x-A)| := abs_add_le _ _
    _ = B*|m-n*x| + n*|B*x-A| := by rw [abs_mul, abs_mul, abs_of_nonneg hB, abs_of_nonneg hn]
    _ ≤ Q*|m-n*x| + (2*Q)*|B*x-A| := by gcongr
    _ < 18 := by linarith

#print axioms triple_identity
#print axioms quartic_identity
#print axioms determinant_window

end Erdos295.HarmonicGap
