import Mathlib.Tactic

namespace Erdos295.SingleCutoff

/-- Strictly between neighbors a/b and c/d with determinant one,
every fraction p/q with positive denominator has q at least b+d.
The two strict inequalities below are cross-multiplied. -/
theorem farey_denominator {a b c d p q : ℤ} (hb : 0 < b) (hd : 0 < d)
    (hdet : b * c - a * d = 1) (hlo : a * q < b * p) (hhi : d * p < c * q) :
    b + d ≤ q := by
  have h₁ : 1 ≤ b * p - a * q := by omega
  have h₂ : 1 ≤ c * q - d * p := by omega
  calc
    b + d ≤ d * (b * p - a * q) + b * (c * q - d * p) := by
      linarith [mul_le_mul_of_nonneg_left h₁ hd.le, mul_le_mul_of_nonneg_left h₂ hb.le]
    _ = (b * c - a * d) * q := by ring
    _ = q := by rw [hdet, one_mul]

/-- A positive gap costs at least 1/(K q²). If a remaining sum of r
unit fractions fits in r/y, this bounds its smallest denominator y. -/
theorem next_tail_bound {gap y r q K : ℚ} (hy : 0 ≤ y) (hK : 0 ≤ K)
    (hsep : 1 ≤ K * q^2 * gap) (hsize : gap * y ≤ r) :
    y ≤ r * K * q^2 := by
  have hscale : 0 ≤ K * q^2 := mul_nonneg hK (sq_nonneg q)
  calc
    y = 1 * y := (one_mul y).symm
    _ ≤ (K * q^2 * gap) * y := mul_le_mul_of_nonneg_right hsep hy
    _ = (K * q^2) * (gap * y) := by ring
    _ ≤ (K * q^2) * r := mul_le_mul_of_nonneg_left hsize hscale
    _ = r * K * q^2 := by ring

def tailSum : List ℕ → ℚ
  | [] => 0
  | y :: ys => 1 / (y : ℚ) + tailSum ys

def denominatorCap (K : ℕ) : ℕ → ℕ → ℕ
  | 0, E => E
  | r + 1, E => denominatorCap K r ((r + 1) * K * E^3)

private theorem tailSum_nonneg (ys : List ℕ) : 0 ≤ tailSum ys := by
  induction ys with
  | nil => simp [tailSum]
  | cons y ys ih => exact add_nonneg (by positivity) ih

private theorem tailSum_le {a : ℕ} (ha : 0 < a) (ys : List ℕ)
    (h : ∀ d ∈ ys, a ≤ d) : tailSum ys ≤ (ys.length : ℚ) / a := by
  induction ys with
  | nil => simp [tailSum]
  | cons d ds ih =>
    have hd := h d (by simp)
    have ht : (1 : ℚ) / d ≤ 1 / a :=
      one_div_le_one_div_of_le (by exact_mod_cast ha) (by exact_mod_cast hd)
    have hr := ih (fun x hx => h x (by simp [hx]))
    simpa [tailSum, add_div, add_comm] using add_le_add ht hr

/-- The complete denominator update for any finite ordered list of positive
denominators. The inputs are the one-sided separation inequality, the initial
denominator bound, and the identity expressing the gap as the tail sum. -/
theorem tail_certificate (α : ℚ) (K : ℕ)
    (sep : ∀ v : ℚ, α < v → 1 ≤ (K : ℚ) * (v.den : ℚ)^2 * (v - α))
    (ys : List ℕ) (u : ℚ) (E : ℕ) (start : u.den ≤ E)
    (pos : ∀ y ∈ ys, 0 < y) (sorted : ys.Pairwise (· ≤ ·))
    (gap : u - α = tailSum ys) : α.den ≤ denominatorCap K ys.length E := by
  induction ys generalizing u E with
  | nil =>
    have heq : u = α := sub_eq_zero.mp gap
    simpa [heq, denominatorCap] using start
  | cons y ys ih =>
    have hy := pos y (by simp)
    have hyQ : (0 : ℚ) < y := by exact_mod_cast hy
    obtain ⟨least, ordered⟩ := List.pairwise_cons.mp sorted
    have allLeast : ∀ d ∈ y :: ys, y ≤ d := by
      intro d hd
      rcases List.mem_cons.mp hd with h | h
      · omega
      · exact least d h
    have hpos : α < u := by
      have := tailSum_nonneg ys
      have hfirst : (0 : ℚ) < 1 / y := by positivity
      simp only [tailSum] at gap
      linarith
    have hsize := (le_div_iff₀ hyQ).mp (gap.trans_le (tailSum_le hy _ allLeast))
    have hyBoundQ := next_tail_bound hyQ.le (Nat.cast_nonneg K) (sep u hpos) hsize
    have hyBound : y ≤ (ys.length + 1) * K * u.den^2 := by exact_mod_cast hyBoundQ
    have hunit : ((1 : ℚ) / y).den = y := by
      simp [one_div, hy.ne']
    have hdvd := Rat.sub_den_dvd u ((1 : ℚ) / y)
    rw [hunit] at hdvd
    have hden := Nat.le_of_dvd (Nat.mul_pos u.den_pos hy) hdvd
    have hnew : (u - 1 / (y : ℚ)).den ≤ (ys.length + 1) * K * E^3 := by
      calc
        _ ≤ u.den * y := hden
        _ ≤ u.den * ((ys.length + 1) * K * u.den^2) := Nat.mul_le_mul_left _ hyBound
        _ = (ys.length + 1) * K * u.den^3 := by ring
        _ ≤ _ := by gcongr
    apply ih _ _ hnew (fun d hd => pos d (by simp [hd])) ordered
    simp only [tailSum] at gap
    linarith

#print axioms farey_denominator
#print axioms next_tail_bound
#print axioms tail_certificate

end Erdos295.SingleCutoff
