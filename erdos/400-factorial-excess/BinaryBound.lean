import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Tactic.Ring

/-!
A necessary bound on the excess of two factorial arguments in Erdős #400.
The statement applies to arbitrary natural inputs, with no computation.
-/

namespace Erdos400

open Nat

/-- The prime part of `(a+b+1) * choose (a+b) b` is at most `a+b+1`.
Use whichever of `a+b+1`, `a+1`, and `b+1` is a unit at the prime. -/
theorem row_factorization_bound (a b p : ℕ) (hp : p.Prime) :
    ((a+b+1) * (a+b).choose b).factorization p ≤ log p (a+b+1) := by
  have hk : b ≤ a+b := by omega
  have shifted (k : ℕ) (hkm : k ≤ a+b) (hunit : ¬ p ∣ k+1) :
      ((a+b+1) * (a+b).choose k).factorization p ≤ log p (a+b+1) := by
    rw [Nat.add_one_mul_choose_eq, Nat.factorization_mul (Nat.choose_ne_zero (by omega))
      (by omega), Finsupp.add_apply, Nat.factorization_eq_zero_of_not_dvd hunit, add_zero]
    exact Nat.factorization_choose_le_log
  by_cases hm : p ∣ a+b+1
  · by_cases hb : p ∣ b+1
    · have ha : ¬ p ∣ a+1 := by
        intro h
        have both : p ∣ (a+b+1)+1 := by
          rw [show (a+b+1)+1 = (a+1)+(b+1) by omega]
          exact Nat.dvd_add h hb
        exact hp.not_dvd_one ((Nat.dvd_add_right hm).mp both)
      rw [← Nat.choose_symm_add]
      exact shifted a (by omega) ha
    · exact shifted b hk hb
  · rw [Nat.factorization_mul (by omega) (Nat.choose_ne_zero hk), Finsupp.add_apply,
      Nat.factorization_eq_zero_of_not_dvd hm, zero_add]
    exact Nat.factorization_choose_le_log.trans (Nat.log_mono_right (by omega))

/-- A witness of excess `r` forces `(r+1)!` to divide the shifted Pascal entry. -/
theorem factorial_excess_dvd_row (a b n r : ℕ) (hs : a+b = n+r)
    (hd : a.factorial * b.factorial ∣ n.factorial) :
    (r+1).factorial ∣ (a+b+1) * (a+b).choose b := by
  obtain ⟨c, hc⟩ := hd
  refine ⟨(n+(r+1)).choose (r+1) * c, ?_⟩
  apply Nat.eq_of_mul_eq_mul_left (Nat.mul_pos (Nat.factorial_pos a) (Nat.factorial_pos b))
  calc
    _ = (a+b+1) * ((a+b).choose b * a.factorial * b.factorial) := by ring
    _ = (a+b+1).factorial := by rw [Nat.add_choose_mul_factorial_mul_factorial, Nat.factorial_succ]
    _ = (n+(r+1)).factorial := by rw [hs, Nat.add_assoc]
    _ = (n+(r+1)).choose (r+1) * n.factorial * (r+1).factorial :=
      (Nat.add_choose_mul_factorial_mul_factorial n (r+1)).symm
    _ = _ := by rw [hc]; ring

/-- All prime parts of `(r+1)!` must be at most `n+r+1`. -/
theorem prime_power_bound_of_factorial_witness (a b n r p : ℕ) (hp : p.Prime)
    (hs : a+b = n+r) (hd : a.factorial * b.factorial ∣ n.factorial) :
    p ^ ((r+1).factorial.factorization p) ≤ n+r+1 := by
  have hn : (a+b+1) * (a+b).choose b ≠ 0 :=
    Nat.mul_ne_zero (by omega) (Nat.choose_ne_zero (by omega))
  have hval := Nat.factorization_le_factorization_of_dvd_right
    (a := p) (factorial_excess_dvd_row a b n r hs hd) (Nat.factorial_ne_zero _) hn
  rw [← hs]
  exact Nat.pow_le_of_le_log (by omega) (hval.trans (row_factorization_bound a b p hp))

/-- The whole consecutive product from `n+1` to `n+r+1` has prime part at
most `n+r+1`. This is the sharper row exclusion used by the finite check. -/
theorem window_prime_power_bound (a b n r p : ℕ) (hp : p.Prime) (hs : a+b = n+r)
    (hd : a.factorial * b.factorial ∣ n.factorial) :
    p ^ ((n+r+1).factorial.factorization p - n.factorial.factorization p) ≤ n+r+1 := by
  have hrow : (a+b+1) * (a+b).choose b ≠ 0 :=
    Nat.mul_ne_zero (by omega) (Nat.choose_ne_zero (by omega))
  have harg : a.factorial * b.factorial ≠ 0 :=
    Nat.mul_ne_zero (Nat.factorial_ne_zero _) (Nat.factorial_ne_zero _)
  have hsplit : (n+r+1).factorial =
      ((a+b+1) * (a+b).choose b) * (a.factorial * b.factorial) := by
    rw [← hs, Nat.factorial_succ, ← Nat.add_choose_mul_factorial_mul_factorial a b]
    ring
  have hsum := congrArg (fun x : ℕ => x.factorization p) hsplit
  change (n+r+1).factorial.factorization p =
    (((a+b+1) * (a+b).choose b) * (a.factorial * b.factorial)).factorization p at hsum
  rw [Nat.factorization_mul hrow harg, Finsupp.add_apply] at hsum
  have harg_le := Nat.factorization_le_factorization_of_dvd_right (a := p) hd harg
    (Nat.factorial_ne_zero _)
  have hlog := row_factorization_bound a b p hp
  rw [hs] at hlog
  rw [hs] at hsum
  exact Nat.pow_le_of_le_log (by omega) (by omega)

/-- The binary form used in the exhaustive uniform-coefficient bound. -/
theorem binary_bound_of_factorial_witness (a b n r : ℕ) (hs : a+b = n+r)
    (hd : a.factorial * b.factorial ∣ n.factorial) :
    2 ^ ((r+1).factorial.factorization 2) ≤ n+r+1 :=
  prime_power_bound_of_factorial_witness a b n r 2 Nat.prime_two hs hd

end Erdos400
