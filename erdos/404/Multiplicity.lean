import Mathlib.NumberTheory.Padics.RingHoms
import Mathlib.Tactic

/-!
# A multiplicity bound for the factorial series of Erdős problem 404

The final theorem checks the new bound at every prime for every binary word.
The paper argument uses the Taylor expansion and the accumulation results of
Durfee, §11.2. The accumulation results are not formalized in this file.
-/

namespace FactorialZeros

variable {p : ℕ} [Fact p.Prime]

private def digit (b : Bool) : ℤ := if b then 1 else 0

/-- The product of the first `j` factors `x+1, x+2, ...`. -/
def rising {R : Type*} [Ring R] (x : R) : ℕ → R
  | 0 => 1
  | j + 1 => (x + 1) * rising (x + 1) j

noncomputable def wordValue (e : ℕ → Bool) (x : ℤ_[p]) : ℤ_[p] :=
  ∑' j, (digit (e j) : ℤ_[p]) * rising x j

/-- An integral Taylor expansion on the residue disc, with zero coefficients
below degree `k`. Durfee 11.11(b) supplies this expansion at an order-`k` zero. -/
def VanishesToOrder (F : ℤ_[p] → ℤ_[p]) (x : ℤ_[p]) (k : ℕ) : Prop :=
  ∃ c : ℕ → ℤ_[p], (∀ i < k, c i = 0) ∧ ∀ h : ℤ_[p], (p : ℤ_[p]) ∣ h →
    HasSum (fun i => c i * h ^ i) (F (x + h))

/-- Evaluation at the negative integer `-(n+1)`, using Horner's rule. -/
private def anchor : ℕ → (ℕ → Bool) → ℤ
  | 0, e => digit (e 0)
  | n + 1, e => digit (e 0) - (n + 1 : ℕ) * anchor n (fun j => e (j + 1))

private theorem hasSum_anchor (n : ℕ) (e : ℕ → Bool) :
    HasSum (fun j => (digit (e j) : ℤ_[p]) * rising (-(n + 1 : ℤ_[p])) j)
      (anchor n e : ℤ_[p]) := by
  induction n generalizing e with
  | zero =>
    have hs := hasSum_single (f := fun j : ℕ =>
      (digit (e j) : ℤ_[p]) * rising (-1 : ℤ_[p]) j) 0 (by
        intro j hj
        obtain ⟨i, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hj
        simp [rising])
    simpa [anchor, rising] using hs
  | succ n ih =>
    rw [← hasSum_nat_add_iff' 1]
    have hs := (ih (fun j => e (j + 1))).mul_left (-(n + 1 : ℤ_[p]))
    simp [anchor, rising, Nat.cast_succ, sub_eq_add_neg, neg_add_rev,
      add_assoc, mul_comm, mul_assoc] at hs ⊢
    rw [show (-1 + -(n : ℤ_[p])) * (anchor n (fun j => e (j + 1)) : ℤ_[p]) =
      -(((n : ℤ_[p]) + 1) * (anchor n (fun j => e (j + 1)) : ℤ_[p])) by ring] at hs
    exact hs

private theorem anchor_ne_zero {n : ℕ} (hn : 2 ≤ n) {e : ℕ → Bool}
    (he : e 0 = true) : anchor n e ≠ 0 := by
  obtain ⟨q, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : n ≠ 0)
  intro hz
  have heq : (1 : ℤ) = (q + 1 : ℕ) * anchor q (fun j => e (j + 1)) := by
    simpa [anchor, digit, he, sub_eq_zero] using hz
  have hd : ((q + 1 : ℕ) : ℤ) ∣ 1 := ⟨_, heq⟩
  have hle := Int.natAbs_le_of_dvd_ne_zero hd (by decide)
  simp at hle
  omega

private theorem anchor_size (n : ℕ) (e : ℕ → Bool) :
    (anchor n e).natAbs ≤ (n + 1) ^ n := by
  induction n generalizing e with
  | zero => cases h : e 0 <;> simp [anchor, digit, h]
  | succ n ih =>
    have hd : (digit (e 0)).natAbs ≤ 1 := by cases e 0 <;> decide
    have hu := ih (fun j => e (j + 1))
    calc
      _ ≤ (digit (e 0)).natAbs +
            (((n + 1 : ℕ) : ℤ) * anchor n (fun j => e (j + 1))).natAbs :=
        Int.natAbs_sub_le ..
      _ ≤ 1 + (n + 1) * (n + 2) ^ n := by
        rw [Int.natAbs_mul, Int.natAbs_natCast]
        exact Nat.add_le_add hd (Nat.mul_le_mul_left _ <|
          hu.trans (Nat.pow_le_pow_left (by omega) _))
      _ ≤ (n + 2) ^ (n + 1) := by
        rw [pow_succ]
        have : 0 < (n + 2) ^ n := pow_pos (by omega) _
        nlinarith

private theorem dvd_of_order {F : ℤ_[p] → ℤ_[p]} {x h : ℤ_[p]} {k : ℕ}
    (horder : VanishesToOrder F x k) (hh : (p : ℤ_[p]) ∣ h) :
    (p : ℤ_[p]) ^ k ∣ F (x + h) := by
  obtain ⟨c, hc, hexp⟩ := horder
  have hs := hexp h hh
  have hd (i : ℕ) : (p : ℤ_[p]) ^ k ∣ c i * h ^ i := by
    by_cases hi : i < k
    · simp [hc i hi]
    · exact dvd_mul_of_dvd_right
        ((pow_dvd_pow_of_dvd hh k).trans (pow_dvd_pow h (by omega))) _
  have hclosed : IsClosed {z : ℤ_[p] | ‖z‖ ≤ (p : ℝ) ^ (-(k : ℤ))} :=
    isClosed_le continuous_norm continuous_const
  rw [← Ideal.mem_span_singleton, ← PadicInt.norm_le_pow_iff_mem_span_pow]
  apply hclosed.mem_of_tendsto hs
  apply Filter.Eventually.of_forall
  intro s
  change ‖∑ i ∈ s, c i * h ^ i‖ ≤ _
  rw [PadicInt.norm_le_pow_iff_mem_span_pow, Ideal.mem_span_singleton]
  exact Finset.dvd_sum fun i _ => hd i

private theorem exists_anchor (x : ℤ_[p]) :
    ∃ n : ℕ, 2 ≤ n ∧ n ≤ p + 1 ∧ (p : ℤ_[p]) ∣ -(n + 1 : ℤ_[p]) - x := by
  let z := -x - 3
  refine ⟨z.zmodRepr + 2, by omega, ?_, ?_⟩
  · have := PadicInt.zmodRepr_lt_p z
    omega
  · rw [← Ideal.mem_span_singleton, ← PadicInt.maximalIdeal_eq_span_p]
    have heq : -((z.zmodRepr + 2 : ℕ) + 1 : ℤ_[p]) - x = z - z.zmodRepr := by
      push_cast
      dsimp [z]
      ring
    rw [heq]
    exact PadicInt.sub_zmodRepr_mem z

/-- Uniform bound for all words, including words of infinite support. -/
theorem multiplicity_bound (e : ℕ → Bool) (he : e 0 = true)
    (x : ℤ_[p]) (k : ℕ) (horder : VanishesToOrder (wordValue e) x k) :
    k < p ^ 2 := by
  obtain ⟨n, hn, hnp, hdisc⟩ := exists_anchor x
  have hv := dvd_of_order horder hdisc
  rw [add_sub_cancel, wordValue, (hasSum_anchor n e).tsum_eq,
    PadicInt.pow_p_dvd_int_iff] at hv
  have hle : p ^ k ≤ (anchor n e).natAbs := by
    simpa using Int.natAbs_le_of_dvd_ne_zero hv (anchor_ne_zero hn he)
  have hp := (Fact.out : p.Prime).two_le
  have hsmall : (anchor n e).natAbs < p ^ (p ^ 2) := by
    by_cases htwo : p = 2
    · subst p
      have hn' : n = 2 ∨ n = 3 := by omega
      rcases hn' with rfl | rfl <;>
        cases h1 : e 1 <;> cases h2 : e 2 <;> cases h3 : e 3 <;>
        norm_num [anchor, digit, he, h1, h2, h3]
    · have hp3 : 3 ≤ p := by omega
      calc
        _ ≤ (n + 1) ^ n := anchor_size n e
        _ ≤ (p ^ 2) ^ n := Nat.pow_le_pow_left (by nlinarith) _
        _ = p ^ (2 * n) := (pow_mul p 2 n).symm
        _ < p ^ (p ^ 2) := Nat.pow_lt_pow_right (by omega) (by nlinarith)
  exact (Nat.pow_lt_pow_iff_right (by omega : 1 < p)).mp (hle.trans_lt hsmall)

#print axioms multiplicity_bound

private def cubicDigits (j : ℕ) : Bool := decide (j = 0 ∨ j = 1 ∨ j = 3)

private theorem cubic_value (x : ℤ_[p]) : wordValue cubicDigits x = (x + 2) ^ 3 := by
  unfold wordValue
  rw [tsum_eq_sum (s := Finset.range 4)]
  · norm_num [Finset.sum_range_succ, cubicDigits, digit, rising]
    ring
  · intro j hj
    have h : ¬(j = 0 ∨ j = 1 ∨ j = 3) := by
      simp only [Finset.mem_range] at hj
      omega
    simp [cubicDigits, digit, h]

/-- At 2 the bound is attained by the actual word with terms 0, 1 and 3. -/
theorem sharp_at_two : ∃ e : ℕ → Bool, e 0 = true ∧
    VanishesToOrder (wordValue e) (-2 : ℤ_[2]) 3 ∧
    ¬ VanishesToOrder (wordValue e) (-2 : ℤ_[2]) 4 := by
  refine ⟨cubicDigits, by decide, ?_, ?_⟩
  · let c (j : ℕ) : ℤ_[2] := if j = 3 then 1 else 0
    refine ⟨c, fun i hi => if_neg (by omega), ?_⟩
    intro h _
    have hs := hasSum_single (f := fun i : ℕ => c i * h ^ i) 3 (by
      intro j hj
      simp [c, hj])
    simpa [cubic_value, c, add_comm, add_assoc] using hs
  · intro ho
    have := multiplicity_bound cubicDigits (by decide) (-2 : ℤ_[2]) 4 ho
    omega

#print axioms sharp_at_two

end FactorialZeros
