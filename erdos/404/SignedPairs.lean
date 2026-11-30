import Mathlib.Data.Int.ModEq
import Mathlib.Tactic

/-! Local branching bounds for signed factorial words. Each digit is encoded by
its value plus one, so subtracting two encoded digits gives their true difference. -/

namespace Erdos404

private def difference (ab : Fin 3 × Fin 3) : ℤ :=
  (ab.1.val : ℤ) - ab.2.val

private def fibre (m t : ℤ) : Finset (Fin 3 × Fin 3) :=
  Finset.univ.filter (fun ab => difference ab ≡ t [ZMOD m])

private theorem reduceTarget (m t : ℤ) :
    fibre m t = fibre m (t % m) := by
  unfold fibre
  apply Finset.filter_congr
  intro ab _
  change (difference ab % m = t % m) ↔ (difference ab % m = (t % m) % m)
  rw [Int.emod_emod]

theorem signedPair_parity (t : ℤ) : (fibre 2 t).card ≤ 5 := by
  have check : ∀ r : Fin 2, (fibre 2 r.val).card ≤ 5 := by decide
  rw [reduceTarget]
  have h := check ⟨(t % 2).toNat, by omega⟩
  simpa only [Int.toNat_of_nonneg (Int.emod_nonneg t (by decide : (2 : ℤ) ≠ 0))] using h

theorem signedPair_multiple_of_four {m : ℤ} (hm : 4 ∣ m) (t : ℤ) :
    (fibre m t).card ≤ 3 := by
  have check : ∀ r : Fin 4, (fibre 4 r.val).card ≤ 3 := by decide
  have hsub : fibre m t ⊆ fibre 4 t := by
    intro ab hab
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hab).2.of_dvd hm⟩
  apply (Finset.card_le_card hsub).trans
  rw [reduceTarget]
  have h := check ⟨(t % 4).toNat, by omega⟩
  simpa only [Int.toNat_of_nonneg (Int.emod_nonneg t (by decide : (4 : ℤ) ≠ 0))] using h

theorem signedPair_exponent_margin : (15 : ℕ)^16 < 2^63 := by decide

end Erdos404
