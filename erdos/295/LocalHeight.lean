import Mathlib.Tactic

namespace Erdos295.LocalHeight

/-- The lower dyadic rounding inequality recovers the true height
of every term in an active group, even after padding and capping. -/
theorem active_lower {z H R w : ℝ}
    (rounded : w ≤ max H (min z R)) (active : H < w) : w ≤ z := by
  rcases le_total (min z R) H with small | large
  · rw [max_eq_left small] at rounded
    linarith
  · rw [max_eq_right large] at rounded
    exact rounded.trans (min_le_left _ _)

/-- Small padded terms only occur before the first active group. -/
theorem padded_inactive {z H R w : ℝ} (small : z ≤ H)
    (rounded : w ≤ max H (min z R)) : w ≤ H := by
  rwa [max_eq_left ((min_le_left _ _).trans small)] at rounded

/-- For uncapped heights, twice the label still bounds the actual height. -/
theorem uncapped_upper {z H R w : ℝ} (uncapped : z ≤ R)
    (rounded : max H (min z R) ≤ 2 * w) : z ≤ 2 * w := by
  rw [min_eq_left uncapped] at rounded
  exact (le_max_right _ _).trans rounded

/-- Clipping each nonnegative height preserves its total up to the cap. -/
theorem sum_clipped {ι : Type*} (s : Finset ι) (z : ι → ℝ) {R : ℝ}
    (hR : 0 ≤ R) (hz : ∀ i ∈ s, 0 ≤ z i) :
    min R (∑ i ∈ s, z i) ≤ ∑ i ∈ s, min (z i) R := by
  classical
  by_cases capped : ∃ i ∈ s, R ≤ z i
  · obtain ⟨i, hi, hit⟩ := capped
    calc
      _ ≤ R := min_le_left _ _
      _ = min (z i) R := (min_eq_right hit).symm
      _ ≤ _ := Finset.single_le_sum (fun j hj => le_min (hz j hj) hR) hi
  · have hsum : (∑ i ∈ s, min (z i) R) = ∑ i ∈ s, z i := by
      apply Finset.sum_congr rfl
      intro i hi
      apply min_eq_left
      by_contra! h
      exact capped ⟨i, hi, h.le⟩
    rw [hsum]
    exact min_le_right _ _

/-- The cumulative rounded height reaches the local root diameter scale. -/
theorem root_mass {ι : Type*} (s : Finset ι) (z w : ι → ℝ) {H R : ℝ}
    (hR : 0 ≤ R) (hz : ∀ i ∈ s, 0 ≤ z i)
    (roundup : ∀ i ∈ s, max H (min (z i) R) ≤ 2 * w i) :
    min R (∑ i ∈ s, z i) ≤ 2 * ∑ i ∈ s, w i := by
  calc
    _ ≤ ∑ i ∈ s, min (z i) R := sum_clipped s z hR hz
    _ ≤ ∑ i ∈ s, 2 * w i := Finset.sum_le_sum (fun i hi =>
      (le_max_right _ _).trans (roundup i hi))
    _ = _ := (Finset.mul_sum _ _ _).symm

#print axioms active_lower
#print axioms padded_inactive
#print axioms uncapped_upper
#print axioms root_mass

end Erdos295.LocalHeight
