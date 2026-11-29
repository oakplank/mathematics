import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Algebra.GCDMonoid.Finset
import Mathlib.Tactic

namespace Erdos295

/-- Any member of (r,r+d] divides the block's binomial coefficient
times the least common multiple of 1,...,d. -/
theorem interval_member_dvd_choose_mul_lcm {r d x : ℕ} (hlo : r < x) (hhi : x ≤ r + d) :
    x ∣ (r+d).choose d * (Finset.Icc 1 d).lcm id := by
  have hx : x ≠ 0 := by omega
  have hd : d ≠ 0 := by omega
  have hl : (Finset.Icc 1 d).lcm id ≠ 0 := by
    apply Finset.lcm_ne_zero_iff.mpr
    intro k hk
    have := (Finset.mem_Icc.mp hk).1
    simpa using (show k ≠ 0 by omega)
  have hc : (r+d).choose d ≠ 0 := Nat.choose_ne_zero (by omega)
  apply (Nat.factorization_le_iff_dvd hx (mul_ne_zero hc hl)).mp
  intro p
  by_cases hp : p.Prime
  · let B := Nat.log p (r+d) + x.factorization p + 1
    have hB : Nat.log p (r+d) < B := by simp only [B]; omega
    have hsmall : Nat.log p d ≤ ((Finset.Icc 1 d).lcm id).factorization p := by
      apply (hp.pow_dvd_iff_le_factorization hl).mp
      have hi : p ^ Nat.log p d ∈ Finset.Icc 1 d :=
        Finset.mem_Icc.mpr ⟨Nat.succ_le_of_lt (pow_pos hp.pos _), Nat.pow_log_le_self p hd⟩
      exact Finset.dvd_lcm (f := id) hi
    have hsubset : Finset.Ioc (Nat.log p d) (x.factorization p) ⊆
        (Finset.Ico 1 B).filter (fun i => p^i ≤ d % p^i + r % p^i) := by
      intro i hi
      obtain ⟨hlog, hpow⟩ := Finset.mem_Ioc.mp hi
      have hlarge := Nat.lt_pow_of_log_lt hp.one_lt hlog
      have hdiv := (hp.pow_dvd_iff_le_factorization hx).mpr hpow
      have hj : r + (x-r) = x := by omega
      have hdiv' : p^i ∣ r%(p^i) + (x-r) := by
        apply Nat.dvd_of_mod_eq_zero
        rw [Nat.mod_add_mod, hj, Nat.mod_eq_zero_of_dvd hdiv]
      have hpos : 0 < r%(p^i) + (x-r) :=
        (Nat.sub_pos_of_lt hlo).trans_le (Nat.le_add_left _ _)
      have hcarry := Nat.le_of_dvd hpos hdiv'
      apply Finset.mem_filter.mpr
      constructor
      · apply Finset.mem_Ico.mpr
        dsimp [B]
        omega
      · rw [Nat.mod_eq_of_lt hlarge]
        omega
    have hlargeCount := Finset.card_le_card hsubset
    rw [Nat.card_Ioc, ← Nat.factorization_choose' hp hB] at hlargeCount
    simp only [Nat.factorization_mul hc hl, Finsupp.add_apply]
    omega
  · simp [Nat.factorization_eq_zero_of_not_prime _ hp]

/-- The corresponding least common multiple for an entire translated interval. -/
theorem interval_lcm_dvd_choose_mul_lcm (r d : ℕ) :
    (Finset.Ioc r (r+d)).lcm id ∣ (r+d).choose d * (Finset.Icc 1 d).lcm id := by
  apply Finset.lcm_dvd
  intro x hx
  obtain ⟨hlo,hhi⟩ := Finset.mem_Ioc.mp hx
  exact interval_member_dvd_choose_mul_lcm hlo hhi

#print axioms interval_member_dvd_choose_mul_lcm
#print axioms interval_lcm_dvd_choose_mul_lcm
end Erdos295
