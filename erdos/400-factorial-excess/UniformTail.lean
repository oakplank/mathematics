import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Tactic

/-! The infinite tail of the uniform coefficient comparison, in integer form. -/

namespace Erdos400.UniformConstant

private theorem four_terms (s : ℕ) :
    s / 2 + s / 4 + s / 8 + s / 16 ≤ s.factorial.factorization 2 := by
  let B := Nat.log 2 s + 5
  rw [Nat.factorization_factorial Nat.prime_two (b := B) (by dsimp [B]; omega)]
  have hs : ({1, 2, 3, 4} : Finset ℕ) ⊆ Finset.Ico 1 B := by
    intro j hj
    simp only [Finset.mem_insert, Finset.mem_singleton] at hj
    simp only [Finset.mem_Ico]
    dsimp [B]
    omega
  have h := Finset.sum_le_sum_of_subset_of_nonneg hs
    (f := fun i => s / 2 ^ i) (fun _ _ _ => Nat.zero_le _)
  simpa [Finset.sum_insert, add_assoc, add_comm, add_left_comm] using h

/-- No excess of at least 128 can attain the proposed largest ratio. -/
theorem uniform_tail (n r : ℕ) (hr : 128 ≤ r) (hrn : r ≤ n)
    (hb : 2 ^ ((r + 1).factorial.factorization 2) ≤ n + r + 1) :
    524928 ^ r < n ^ 22 := by
  let v := (r + 1).factorial.factorization 2
  have hfour : (r+1)/2 + (r+1)/4 + (r+1)/8 + (r+1)/16 ≤ v := four_terms _
  have hexp : 39*r ≤ 44*(v-2) := by omega
  have hv : 2 ≤ v := by omega
  have htwo : 2 ^ (v-2) ≤ n := by
    have heq : 2 ^ (v-2) * 4 = 2 ^ v := by
      calc
        _ = 2 ^ ((v-2)+2) := by rw [pow_add]; norm_num
        _ = _ := by congr 1; omega
    change 2 ^ v ≤ n + r + 1 at hb
    omega
  have hsmall : (524928 : ℕ)^2 < 2^39 := by decide
  have hh : (524928 ^ r : ℕ)^2 < (n^22)^2 := by
    calc
      _ = ((524928 : ℕ)^2)^r := by rw [← pow_mul, ← pow_mul, Nat.mul_comm r 2]
      _ < (2^39 : ℕ)^r := Nat.pow_lt_pow_left hsmall (by omega)
      _ = (2 : ℕ)^(39*r) := (pow_mul _ _ _).symm
      _ ≤ (2 : ℕ)^(44*(v-2)) := Nat.pow_le_pow_right (by decide) hexp
      _ = ((2 : ℕ)^(v-2))^44 := by rw [← pow_mul, Nat.mul_comm]
      _ ≤ n^44 := Nat.pow_le_pow_left htwo _
      _ = (n^22)^2 := by rw [← pow_mul]
  by_contra! h
  exact (not_le_of_gt hh) (Nat.pow_le_pow_left h 2)

end Erdos400.UniformConstant
