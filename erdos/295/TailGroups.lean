import Mathlib.Tactic

namespace Erdos295.TailGroups

/-- Each listed weight stays in the current group under the cumulative rule. -/
def staysInGroup (K : ℕ) : ℕ → List ℕ → Prop
  | _, [] => True
  | s, w :: ws => w ≤ K * s ∧ staysInGroup K (s + 2 * w) ws

/-- Total mass after m successive weights that do not begin a new group. -/
theorem mass_after_nongaps (K s : ℕ) (ws : List ℕ) (fit : staysInGroup K s ws) :
    s + 2 * ws.sum ≤ s * (1 + 2 * K)^ws.length := by
  induction ws generalizing s with
  | nil => simp
  | cons w ws ih =>
    obtain ⟨hw, hws⟩ := fit
    calc
      s + 2 * (w :: ws).sum = (s + 2 * w) + 2 * ws.sum := by simp; ring
      _ ≤ (s + 2 * w) * (1 + 2 * K)^ws.length := ih _ hws
      _ ≤ (s * (1 + 2 * K)) * (1 + 2 * K)^ws.length := by gcongr; nlinarith
      _ = s * (1 + 2 * K)^(w :: ws).length := by simp [pow_succ]; ring

/-- A fresh group's cost is controlled by its first weight and the
number of subsequent terms in this group. -/
theorem mass_of_group {K s h : ℕ} (hK : 1 ≤ K) (gap : K * s < h)
    (ws : List ℕ) (fit : staysInGroup K (s + 2 * h) ws) :
    s + 2 * h + 2 * ws.sum ≤ 3 * h * (1 + 2 * K)^ws.length := by
  have hs : s ≤ K * s := by simpa using Nat.mul_le_mul_right s hK
  exact (mass_after_nongaps K _ ws fit).trans (Nat.mul_le_mul_right _ (by omega))

/-- Multiplying a per-group exponential bound gives one exponent per term. -/
theorem product_over_groups (C : ℕ) (groups : List (List ℕ)) :
    (groups.map (fun g => C^g.length)).prod = C^groups.flatten.length := by
  induction groups with
  | nil => simp
  | cons g gs ih => simp [ih, pow_add]

#print axioms mass_after_nongaps
#print axioms mass_of_group
#print axioms product_over_groups

end Erdos295.TailGroups
