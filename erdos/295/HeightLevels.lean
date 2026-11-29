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

#print axioms finish_le
#print axioms first_level
#print axioms spaced_heights

end Erdos295.HeightLevels
