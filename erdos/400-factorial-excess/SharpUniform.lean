import BinaryBound
import UniformConstant
import UniformTail
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-! Exact uniform two-factor bound. The hypotheses use the original factorials. -/

namespace Erdos400.UniformConstant

private theorem maximizer_sorted (n r a b : ℕ) (hn : 2 ≤ n) (hab : a ≤ b)
    (hs : a + b = n + r) (hd : a.factorial * b.factorial ∣ n.factorial)
    (hc : n ^ 22 ≤ 524928 ^ r) :
    n = 524928 ∧ r = 22 ∧ a = 230111 ∧ b = 294839 := by
  have hpos : 1 ≤ r := by
    by_contra! h
    have hr : r = 0 := by omega
    have hlarge : 1 < n ^ 22 :=
      lt_of_lt_of_le (by decide : 1 < (2 : ℕ) ^ 22) (Nat.pow_le_pow_left hn _)
    simp [hr] at hc
    omega
  have hb := Erdos400.binary_bound_of_factorial_witness a b n r hs hd
  have hbn : b ≤ n := by
    have hf := Nat.le_of_dvd n.factorial_pos ((dvd_mul_left b.factorial a.factorial).trans hd)
    by_contra! h
    exact (not_lt_of_ge hf) (Nat.factorial_lt_of_lt (by omega) h)
  by_cases ht : 128 ≤ r
  · exact False.elim ((not_le_of_gt (uniform_tail n r ht (by omega) hb)) hc)
  · have hrw : rowOK n r = true := rowOK_of_prime_bounds
      (fun p hp => Erdos400.window_prime_power_bound a b n r p hp hs hd)
    have hbl : 2 ^ legendre 2 (r+1) ≤ n+r+1 := by
      simpa [legendre_eq Nat.prime_two] using hb
    exact finite_exclusion hn hpos (by omega) hab hs hd hc hbl hrw

/-- The integer form compares the normalized excess for two arbitrary factorials
with the normalized excess of the Elkies pair. It also identifies all ties. -/
theorem sharp_uniform (n r a b : ℕ) (hn : 2 ≤ n) (hs : a+b = n+r)
    (hd : a.factorial * b.factorial ∣ n.factorial) :
    524928 ^ r ≤ n ^ 22 ∧
    (n ^ 22 = 524928 ^ r →
      n = 524928 ∧ r = 22 ∧
      ((a = 230111 ∧ b = 294839) ∨ (b = 230111 ∧ a = 294839))) := by
  have classify (hc : n^22 ≤ 524928^r) :
      n = 524928 ∧ r = 22 ∧
      ((a = 230111 ∧ b = 294839) ∨ (b = 230111 ∧ a = 294839)) := by
    rcases le_total a b with h | h
    · obtain ⟨hn', hr', ha, hb⟩ := maximizer_sorted n r a b hn h hs hd hc
      exact ⟨hn', hr', Or.inl ⟨ha,hb⟩⟩
    · obtain ⟨hn', hr', hb, ha⟩ := maximizer_sorted n r b a hn h
        (by simpa [add_comm] using hs) (by simpa [mul_comm] using hd) hc
      exact ⟨hn', hr', Or.inr ⟨hb,ha⟩⟩
  constructor
  · by_contra! h
    obtain ⟨hn', hr', _⟩ := classify h.le
    subst n
    subst r
    exact (lt_irrefl _) h
  · exact fun h => classify h.le

/-- The original real inequality, including pairs with nonpositive excess. -/
theorem sharp_log_bound (n a b : ℕ) (hn : 2 ≤ n)
    (hd : a.factorial * b.factorial ∣ n.factorial) :
    (a : ℝ) + b - n ≤ (22 / Real.log 524928) * Real.log n := by
  have hlog : 0 < Real.log (524928 : ℝ) := Real.log_pos (by norm_num)
  have hnlog : 0 ≤ Real.log (n : ℝ) := Real.log_nonneg (by exact_mod_cast (show 1 ≤ n by omega))
  by_cases hs : n ≤ a+b
  · let r := a+b-n
    have hsum : a+b=n+r := by dsimp [r]; omega
    have hp := (sharp_uniform n r a b hn hsum hd).1
    have hpow : (524928 : ℝ)^r ≤ (n : ℝ)^22 := by exact_mod_cast hp
    have hl := Real.log_le_log (by positivity) hpow
    rw [Real.log_pow, Real.log_pow] at hl
    have hrs : (a : ℝ)+b = n+(r:ℝ) := by exact_mod_cast hsum
    have he : (a : ℝ)+b-n = r := by linarith only [hrs]
    rw [he, div_mul_eq_mul_div, le_div_iff₀ hlog]
    exact_mod_cast hl
  · have hsum : (a : ℝ)+b ≤ n := by exact_mod_cast (show a+b ≤ n by omega)
    exact le_trans (by linarith) (mul_nonneg (div_nonneg (by norm_num) hlog.le) hnlog)

/-- The least real coefficient valid at every input starting at two. -/
theorem best_log_constant :
    IsLeast {c : ℝ | ∀ n a b : ℕ, 2 ≤ n →
      a.factorial * b.factorial ∣ n.factorial →
      (a : ℝ) + b - n ≤ c * Real.log n} (22 / Real.log 524928) := by
  constructor
  · intro n a b hn hd
    exact sharp_log_bound n a b hn hd
  · intro c hc
    apply (div_le_iff₀ (Real.log_pos (by norm_num : (1 : ℝ) < 524928))).mpr
    have h := hc 524928 230111 294839 (by decide) elkies_witness
    norm_num at h
    exact h

end Erdos400.UniformConstant
