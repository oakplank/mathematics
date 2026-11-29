import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace Erdos284

/-- Denominators are listed in decreasing order, with a lower cutoff. -/
def Expansion (N k : ℕ) : Prop :=
  ∃ ds : List ℕ, ds.length = k ∧ ds.Pairwise (· > ·) ∧
    (∀ d ∈ ds, N ≤ d) ∧ (ds.map (fun d => (1 : ℚ) / d)).sum = 1

theorem lengthen {N k : ℕ} (hN : 2 ≤ N) (h : Expansion N k) :
    Expansion N (k + 1) := by
  obtain ⟨ds, hk, hsort, hall, hsum⟩ := h
  cases ds with
  | nil => simp at hsum
  | cons d rest =>
    have hd := hall d (by simp)
    have hd2 : 2 ≤ d := le_trans hN hd
    have hnext : d + 1 < d * (d + 1) := by nlinarith
    obtain ⟨hgt, hrest⟩ := List.pairwise_cons.mp hsort
    have hid : (1 : ℚ) / ((d * (d + 1) : ℕ) : ℚ) +
        1 / ((d + 1 : ℕ) : ℚ) = 1 / (d : ℚ) := by
      push_cast
      have hd0 : (d : ℚ) ≠ 0 := by exact_mod_cast (by omega : d ≠ 0)
      have hd1 : (d : ℚ) + 1 ≠ 0 := by positivity
      field_simp
      ring
    refine ⟨d * (d+1) :: (d+1) :: rest, ?_, ?_, ?_, ?_⟩
    · simp at hk ⊢
      omega
    · refine List.pairwise_cons.mpr ⟨?_, List.pairwise_cons.mpr ⟨?_, hrest⟩⟩
      · intro j hj
        rcases List.mem_cons.mp hj with rfl | hj
        · exact hnext
        · have := hgt j hj
          omega
      · intro j hj
        have := hgt j hj
        omega
    · intro j hj
      rcases List.mem_cons.mp hj with rfl | hj
      · omega
      rcases List.mem_cons.mp hj with rfl | hj
      · omega
      · exact hall j (List.mem_cons_of_mem _ hj)
    · change 1 / ((d * (d+1) : ℕ) : ℚ) + (1 / ((d+1 : ℕ) : ℚ) +
        (rest.map (fun j => (1 : ℚ) / j)).sum) = 1
      rw [← add_assoc, hid]
      exact hsum

theorem atMost_iff_exact {N k : ℕ} (hN : 2 ≤ N) :
    (∃ j ≤ k, Expansion N j) ↔ Expansion N k := by
  constructor
  · rintro ⟨j, hj, hex⟩
    induction k, hj using Nat.le_induction with
    | base => exact hex
    | succ n hn ih => exact lengthen hN ih
  · intro hex
    exact ⟨k, le_rfl, hex⟩

/-- Algebraic form of the distribution identity after dividing the integral
at the steps of the generalized inverse; p is any primitive. -/
theorem staircase {a : ℝ} (p d : ℝ → ℝ) (m : ℕ) :
    (∑ i ∈ Finset.range m, (p (d (i + 1 : ℕ) + a) - p (d i)))
    = (∑ i ∈ Finset.range m, (p (d (i + 1 : ℕ) + a) - p (d (i + 1 : ℕ))))
      + p (d m) - p (d 0) := by
  induction m with
  | zero => simp
  | succ m ih =>
    simp only [Finset.sum_range_succ]
    rw [ih]
    ring

#print axioms atMost_iff_exact
#print axioms staircase

end Erdos284
