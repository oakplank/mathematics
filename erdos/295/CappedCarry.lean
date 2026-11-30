import Mathlib.Tactic

namespace Erdos295.CappedCarry

open Multiset

/-- After multiplying by the common odd part, exponent j has weight 2^(-j). -/
def weight (j : ℕ) : ℚ := 1 / 2 ^ j

def mass (s : Multiset ℕ) : ℚ := (s.map weight).sum

@[simp] theorem mass_cons (j : ℕ) (s : Multiset ℕ) :
    mass (j ::ₘ s) = weight j + mass s := by simp [mass]

theorem mass_nonneg (s : Multiset ℕ) : 0 ≤ mass s := by
  induction s using Multiset.induction_on with
  | empty => simp [mass]
  | cons j s ih =>
    rw [mass_cons]
    have hj : 0 ≤ weight j := by unfold weight; positivity
    linarith

theorem carry_identity (j : ℕ) : weight (j+1) + weight (j+1) = weight j := by
  simp [weight, pow_succ]
  ring

/-- In one odd-part class, a mass below two allows all duplicates to be
removed while preserving the sum and both the length and exponent bounds. -/
theorem consolidate (s : Multiset ℕ) (K : ℕ) (hm : mass s < 2)
    (hb : ∀ j ∈ s, j ≤ K) :
    ∃ t : Multiset ℕ, t.Nodup ∧ mass t = mass s ∧ t.card ≤ s.card ∧
      ∀ j ∈ t, j ≤ K := by
  by_cases hn : s.Nodup
  · exact ⟨s, hn, rfl, le_rfl, hb⟩
  rw [Multiset.nodup_iff_ne_cons_cons] at hn
  push Not at hn
  obtain ⟨j, rest, rfl⟩ := hn
  cases j with
  | zero =>
    have hr := mass_nonneg rest
    simp [weight] at hm
    linarith
  | succ j =>
    have heq : mass (j ::ₘ rest) = mass ((j+1) ::ₘ (j+1) ::ₘ rest) := by
      simp only [mass_cons]
      rw [← add_assoc, carry_identity]
    have htop : j+1 ≤ K := hb (j+1) (by simp)
    have hb' : ∀ i ∈ j ::ₘ rest, i ≤ K := by
      intro i hi
      rcases Multiset.mem_cons.mp hi with rfl | hr
      · omega
      · exact hb i (by simp [hr])
    obtain ⟨t, ht, hmass, hcard, hcap⟩ :=
      consolidate (j ::ₘ rest) K (heq ▸ hm) hb'
    refine ⟨t, ht, hmass.trans heq, ?_, hcap⟩
    simp only [Multiset.card_cons] at hcard ⊢
    omega
termination_by s.card
decreasing_by
  subst_vars
  simp

#print axioms consolidate

end Erdos295.CappedCarry
