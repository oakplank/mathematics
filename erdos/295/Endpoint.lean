import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Data.Nat.Factorial.BigOperators
import Mathlib.Algebra.BigOperators.Associated
import Mathlib.Tactic

namespace Erdos295

/-- Bound a binomial coefficient by the contributions of its small prime
factors and one copy of each large prime factor. The small-prime count is
at most the number of all primes up to the threshold. -/
theorem choose_large_prime_product {n k s : Nat} (hn : 0 < n) (hk : k ≤ n)
    (hs : n < (s + 1)^2) :
    n.choose k ≤ n ^ ((n.choose k).primeFactors.filter (· ≤ s)).card *
      ∏ p ∈ (n.choose k).primeFactors.filter (s < ·), p := by
  let S := (n.choose k).primeFactors
  let f := fun p : Nat => p ^ (n.choose k).factorization p
  have hprod : ∏ p ∈ S, f p = n.choose k :=
    Nat.prod_factorization_pow_eq_self (Nat.choose_ne_zero hk)
  rw [← Finset.prod_filter_mul_prod_filter_not S (· ≤ s)] at hprod
  simp only [not_le] at hprod
  calc
    n.choose k = _ := hprod.symm
    _ ≤ _ := by
      apply Nat.mul_le_mul
      · calc
          _ ≤ ∏ _p ∈ S.filter (· ≤ s), n :=
            Finset.prod_le_prod' fun _ _ => Nat.pow_factorization_choose_le hn
          _ = _ := Finset.prod_const _
      · apply Finset.prod_le_prod'
        intro p hp
        obtain ⟨hpS,hsp⟩ := Finset.mem_filter.mp hp
        have hsq : n < p^2 := hs.trans_le (by gcongr; omega)
        exact (pow_right_mono₀ (Nat.prime_of_mem_primeFactors hpS).one_lt.le
          (Nat.factorization_choose_le_one hsq)).trans (pow_one p).le

/-- Integer form of the lower bound (n/d)^d for the interval's binomial
coefficient. -/
theorem interval_choose_lower {n d : Nat} (hn : 0 < n) :
    n^d ≤ d^d * (n+d-1).choose d := by
  have h := Nat.pow_sub_le_descFactorial (n+d-1) d
  rw [show n+d-1+1-d = n by omega, Nat.descFactorial_eq_factorial_mul_choose] at h
  exact h.trans (Nat.mul_le_mul_right _ (Nat.factorial_le_pow d))

/-- Each prime supplied by the binomial coefficient divides an actual
integer in the interval. -/
theorem prime_hits_interval {n d p : Nat} (hn : 0 < n) (hp : p.Prime)
    (hc : p ∣ (n+d-1).choose d) : ∃ x, n ≤ x ∧ x < n+d ∧ p ∣ x := by
  have h : p ∣ (n+d-1).descFactorial d := by
    rw [Nat.descFactorial_eq_factorial_mul_choose]
    exact dvd_mul_of_dvd_right hc _
  rw [Nat.descFactorial_eq_prod_range] at h
  obtain ⟨i,hi,hd⟩ := (hp.prime.dvd_finsetProd_iff _).mp h
  have hi' := Finset.mem_range.mp hi
  exact ⟨n+d-1-i, by omega, by omega, hd⟩

/-- Clear denominators when a lower and an upper endpoint are respectively
p*u and p*v. A prime cannot disappear from their difference through a
factor d coprime to p, since 0 < v-u < p. -/
theorem endpoint_prime {p u v d t : Nat} (hp : p.Prime) (hu : u < v)
    (hv : v < p) (h : d * (v-u) = p*t) : p ∣ d := by
  have hd : p ∣ d * (v-u) := ⟨t, h⟩
  rcases hp.dvd_mul.mp hd with h1 | h2
  · exact h1
  · have := Nat.le_of_dvd (by omega : 0 < v-u) h2
    omega

#print axioms endpoint_prime
#print axioms choose_large_prime_product
#print axioms interval_choose_lower
#print axioms prime_hits_interval

end Erdos295
