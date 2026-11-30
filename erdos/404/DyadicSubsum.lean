import Mathlib.RingTheory.Polynomial.Cyclotomic.Eval
import Mathlib.RingTheory.Polynomial.Cyclotomic.Roots
import Mathlib.Tactic

/-!
The finite divisibility step in the binary factorial subsum argument.
An index t in S denotes a character of order 2^(t+1).
-/

open Polynomial

namespace DyadicSubsum

theorem mass_dvd_of_zeros (S : Finset ℕ) (P : ℤ[X])
    (z : ℕ → ℂ) (hz : ∀ t, IsPrimitiveRoot (z t) (2 ^ (t + 1)))
    (hP : ∀ t ∈ S, aeval (z t) P = 0) :
    (2 : ℤ) ^ S.card ∣ P.eval 1 := by
  induction S using Finset.induction_on generalizing P with
  | empty => simp
  | @insert t S ht ih =>
    have hpos : 0 < 2 ^ (t + 1) := by positivity
    have hd : cyclotomic (2 ^ (t + 1)) ℤ ∣ P := by
      rw [cyclotomic_eq_minpoly (hz t) hpos]
      exact minpoly.isIntegrallyClosed_dvd ((hz t).isIntegral hpos)
        (hP t (Finset.mem_insert_self _ _))
    obtain ⟨Q, rfl⟩ := hd
    have hQ : ∀ j ∈ S, aeval (z j) Q = 0 := by
      intro j hj
      have h := hP j (Finset.mem_insert_of_mem hj)
      rw [map_mul, mul_eq_zero] at h
      apply h.resolve_left
      intro hzero
      have hr : (cyclotomic (2 ^ (t + 1)) ℂ).IsRoot (z j) := by
        simpa [aeval_def, eval₂_eq_eval_map, IsRoot.def] using hzero
      have he := ((isRoot_cyclotomic_iff.mp hr).unique (hz j))
      have htj : t = j := by
        have := Nat.pow_right_injective (a := 2) (by decide) he
        omega
      exact ht (htj ▸ hj)
    have hdiv := ih Q hQ
    rw [Finset.card_insert_of_notMem ht, pow_succ, eval_mul,
      eval_one_cyclotomic_prime_pow]
    simpa [mul_comm] using mul_dvd_mul_left (2 : ℤ) hdiv

/-- If the prefix times the tail vanishes at every listed character, and the
tail is nonzero there, the number of prefixes has the indicated divisor. -/
theorem mass_dvd_of_uniform_extension (S : Finset ℕ) (P T : ℤ[X])
    (z : ℕ → ℂ) (hz : ∀ t, IsPrimitiveRoot (z t) (2 ^ (t + 1)))
    (hflat : ∀ t ∈ S, aeval (z t) (P * T) = 0)
    (htail : ∀ t ∈ S, aeval (z t) T ≠ 0) :
    (2 : ℤ) ^ S.card ∣ P.eval 1 := by
  apply mass_dvd_of_zeros S P z hz
  intro t ht
  exact (mul_eq_zero.mp (by simpa only [map_mul] using hflat t ht)).resolve_right (htail t ht)

end DyadicSubsum
