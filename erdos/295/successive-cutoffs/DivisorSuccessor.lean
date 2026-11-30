import Mathlib.Tactic

/-! The exact reciprocal replacement used in the adjacent-cutoff theorem. -/

namespace DivisorSuccessor

theorem fourTermIdentity (n d : ℚ) (hn : 0 < n) (hd : 0 < d) :
    1 / n = 1 / (55 * ((n + d) / 20)) + 1 / (60 * ((n + d) / 20)) +
      1 / (66 * ((n + d) / 20)) + 1 / (n + n ^ 2 / d) := by
  have hsum : 0 < n + d := by positivity
  have htail : n + n ^ 2 / d = n * (n + d) / d := by
    field_simp
    ring
  rw [htail]
  field_simp [ne_of_gt hn, ne_of_gt hd, ne_of_gt hsum]
  ring

theorem twoTermIdentity (b d : ℚ) (hb : 0 < b) (hd : 0 < d) :
    1 / b = 1 / (b + d) + 1 / (b + b ^ 2 / d) := by
  have hsum : 0 < b + d := by positivity
  have htail : b + b ^ 2 / d = b * (b + d) / d := by
    field_simp
    ring
  rw [htail]
  field_simp [ne_of_gt hb, ne_of_gt hd, ne_of_gt hsum]

theorem denominatorBounds (n d : ℚ) (hn : 0 < n) (hd : 0 < d)
    (hsize : 5 * d ≤ n) :
    11 * n / 4 < 55 * ((n + d) / 20) ∧
    55 * ((n + d) / 20) < 60 * ((n + d) / 20) ∧
    60 * ((n + d) / 20) < 66 * ((n + d) / 20) ∧
    66 * ((n + d) / 20) < 4 * n ∧
    6 * n ≤ n + n ^ 2 / d := by
  refine ⟨by linarith, by linarith, by linarith, by linarith, ?_⟩
  have h : 5 * n * d ≤ n ^ 2 := by
    nlinarith [mul_nonneg hn.le (sub_nonneg.mpr hsize)]
  have h' : 5 * n ≤ n ^ 2 / d := (le_div_iff₀ hd).mpr h
  linarith

theorem example18 :
    (1 : ℚ) / 18 = 1 / 55 + 1 / 60 + 1 / 66 + 1 / 180 := by norm_num

theorem closePair (n R : ℚ) (hn : 0 < n) (hR : 0 < R) :
    1 / (n * (1 + 1 / R)) + 1 / (n * (1 + R)) = 1 / n := by
  have h1 : 1 + 1 / R = (1 + R) / R := by
    field_simp
    ring
  have h2 : 0 < 1 + R := by positivity
  rw [h1]
  field_simp [ne_of_gt hn, ne_of_gt hR, ne_of_gt h2]
  exact add_comm _ _

theorem threeWeights (n a b c : ℚ) (hn : 0 < n)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    1 / (n * (a + b + c) / a) + 1 / (n * (a + b + c) / b) +
    1 / (n * (a + b + c) / c) = 1 / n := by
  have hsum : 0 < a + b + c := by positivity
  field_simp [ne_of_gt hn, ne_of_gt ha, ne_of_gt hb, ne_of_gt hc, ne_of_gt hsum]

theorem symmetricThree (x m : ℚ) (hx : 0 < x) (hm : 1 < m) :
    1 / (3 * m * x / (m + 1)) + 1 / (3 * x) + 1 / (3 * m * x / (m - 1)) =
      1 / x := by
  have hm0 : 0 < m := by linarith
  have hp : 0 < m + 1 := by linarith
  have hs : 0 < m - 1 := by linarith
  field_simp [ne_of_gt hx, ne_of_gt hm0, ne_of_gt hp, ne_of_gt hs]
  ring

theorem thirdDenominatorBound (p a b c d : ℚ) (hp : 0 < p) (ha : 11 * p / 4 < a)
    (hab : a < b) (hcd : c < d) (hs : 1 / p = 1 / a + 1 / b + 1 / c + 1 / d) :
    c < 22 * p / 3 := by
  by_contra! hc
  have hp1 : 0 < 11 * p / 4 := by positivity
  have hp2 : 0 < 22 * p / 3 := by positivity
  have h1 := one_div_lt_one_div_of_lt hp1 ha
  have h2 := one_div_lt_one_div_of_lt hp1 (ha.trans hab)
  have h3 := one_div_le_one_div_of_le hp2 hc
  have h4 := one_div_le_one_div_of_le hp2 (hc.trans hcd.le)
  have hv : 1 / (11 * p / 4) + 1 / (11 * p / 4) +
      1 / (22 * p / 3) + 1 / (22 * p / 3) = 1 / p := by
    field_simp [ne_of_gt hp]
    ring
  linarith

/-- A positive cleared numerator congruent to zero modulo a prime forces a height bound. -/
theorem primeBoundOfClearedIdentity {p u v a cap : ℕ} (hp : p.Prime)
    (hu : 0 < u) (hcap : u ≤ cap) (hv : ¬ p ∣ v) (h : u * v = p * a) :
    p ≤ cap := by
  have hprod : p ∣ u * v := ⟨a, h⟩
  have hdiv : p ∣ u := (hp.dvd_mul.mp hprod).resolve_right hv
  exact (Nat.le_of_dvd hu hdiv).trans hcap

end DivisorSuccessor
