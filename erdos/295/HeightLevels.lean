import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic

namespace Erdos295.HeightLevels

/-- One pair gives the height and the number of copies of that height. -/
abbrev Level := ℕ × ℕ

def finish (s : ℕ) : List Level → ℕ
  | [] => s
  | (w, m) :: ls => finish (s + 2 * m * w) ls

def fits (K s : ℕ) : List Level → Prop
  | [] => True
  | (w, m) :: ls => w ≤ K * s ∧ fits K (s + 2 * m * w) ls

def cost (K : ℕ) : List Level → ℕ
  | [] => 1
  | (_, m) :: ls => (1 + 2 * m * K) * cost K ls

/-- Keeping all m copies together incurs one factor linear in m. -/
theorem finish_le (K s : ℕ) (ls : List Level) (ok : fits K s ls) :
    finish s ls ≤ s * cost K ls := by
  induction ls generalizing s with
  | nil => simp [finish, cost]
  | cons p ls ih =>
    rcases p with ⟨w, m⟩
    obtain ⟨hw, hls⟩ := ok
    have h : s + 2 * m * w ≤ s * (1 + 2 * m * K) := by
      calc
        _ ≤ s + 2 * m * (K * s) := Nat.add_le_add_left (Nat.mul_le_mul_left _ hw) _
        _ = _ := by ring
    change finish (s + 2 * m * w) ls ≤ s * ((1 + 2 * m * K) * cost K ls)
    simpa only [Nat.mul_assoc] using
      (ih _ hls).trans (Nat.mul_le_mul_right (cost K ls) h)

/-- The first occupied height in a group also costs only a linear factor. -/
theorem first_level (K s h m : ℕ) (hK : 1 ≤ K) (gap : K * s < h) :
    s + 2 * m * h ≤ h * (1 + 2 * m) := by
  have hs : s ≤ K * s := by simpa using Nat.mul_le_mul_right s hK
  calc
    _ ≤ h + 2 * m * h := Nat.add_le_add_right (hs.trans gap.le) _
    _ = _ := by ring

/-- Two intervening binary exponents separate heights by a factor of two.
For height = log d, that is a squaring of the denominator. -/
theorem spaced_heights (x y w v : ℝ) (hx : x < 2 * w) (hw : 4 * w ≤ v)
    (hy : v ≤ y) : 2 * x < y := by linarith

/-- The worked constant in Bloom and van Doorn, Section 5. -/
theorem worked_coefficient : 61 / Real.log 2 < 89 := by
  apply (div_lt_iff₀ (Real.log_pos (by norm_num : (1 : ℝ) < 2))).2
  linarith [Real.log_two_gt_d9]

/-- Section 7. The block overshoot and the loss per tail term imply the
profile budget after appending the final entry. Here j counts extra block
terms, q counts tail terms, and loss is the full block sum minus one. -/
theorem revised_tail_budget {X M L j q loss : ℝ}
    (hX : 0 < X) (hlog : 1 ≤ Real.log X) (hM : 2 * X ≤ M)
    (hj0 : 0 ≤ j) (hj : j ≤ 91 * Real.log X) (hL : 0 < L) (hLX : L ≤ 6 * X)
    (hq : 0 ≤ q) (hblock : loss ≤ (j + 1) / M)
    (htail : q * (1 / L - 1 / (20 * X)) ≤ loss) :
    q + 1 ≤ 512 * Real.log X := by
  have hcost : 1 / (10 * X) ≤ 1 / L - 1 / (20 * X) := by
    have h := one_div_le_one_div_of_le hL hLX
    have hnum : 1 / (10 * X) ≤ 1 / (6 * X) - 1 / (20 * X) := by
      field_simp
      linarith
    linarith
  have hcut : q / (10 * X) ≤ (j + 1) / (2 * X) := calc
    q / (10 * X) = q * (1 / (10 * X)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hcost hq
    _ ≤ _ := htail
    _ ≤ _ := hblock
    _ ≤ _ := div_le_div_of_nonneg_left (by linarith) (by positivity) hM
  have hprod := (div_le_div_iff₀ (by positivity) (by positivity)).mp hcut
  have hcount : q ≤ 5 * (j + 1) := by
    apply (mul_le_mul_iff_left₀ hX).mp
    linarith
  linarith

#print axioms worked_coefficient
#print axioms revised_tail_budget
#print axioms finish_le
#print axioms first_level
#print axioms spaced_heights

end Erdos295.HeightLevels
