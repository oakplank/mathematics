import Mathlib.Algebra.Polynomial.Taylor
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
The one-digit lifting calculation for the shell estimate in
`odd-prime-positive-measure.md`. Here `k` is the previous depth `d - 1`.
The result applies to every prime, including 2, and every integral polynomial.
The global Haar measure and the estimates for the Fourier shells are separate.
-/

open Polynomial

namespace FactorialShell

/-- Divide the Taylor expansion by the previous value scale. The change from
the affine digit equation has another factor of `p`. -/
private theorem factor_digit (p : ℤ) (P : ℤ[X]) (x a u z : ℤ) (k l : ℕ)
    (hk : 2 * l + 1 ≤ k) (hv : P.eval x = p^k * a)
    (hs : P.derivative.eval x = p^l * u) :
    ∃ c : ℤ, P.eval (x + p^(k-l) * z) = p^k * (a + u*z + p*c) := by
  let b := p^((k-l)*2 - (k+1))
  have hquad : (p^(k-l))^2 = p^(k+1) * b := by
    dsimp [b]
    rw [← pow_mul, ← pow_add]
    congr 1
    omega
  have hlin : p^l * p^(k-l) = p^k := by
    rw [← pow_add]
    congr 1
    omega
  obtain ⟨c, he⟩ := exists_mul_sq_add_linear_part_eq_eval_add P x (p^(k-l) * z)
  refine ⟨b*c*z^2, ?_⟩
  rw [← he, hs, hv, mul_pow, hquad]
  calc
    _ = p^k*a + (p^l*p^(k-l))*(u*z) + p^(k+1)*(b*c*z^2) := by ring
    _ = _ := by rw [hlin, pow_succ]; ring

/-- With a fixed representative `z` for a digit, passing the next depth is
equivalent to one affine equation in the residue field. -/
theorem next_depth_iff (p : ℕ) [hp : Fact p.Prime] (P : ℤ[X])
    (x a u z : ℤ) (k l : ℕ) (hk : 2 * l + 1 ≤ k)
    (hv : P.eval x = (p : ℤ)^k * a) (hs : P.derivative.eval x = (p : ℤ)^l * u) :
    (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l) * z) ↔
      (a : ZMod p) + (u : ZMod p) * (z : ZMod p) = 0 := by
  obtain ⟨c, he⟩ := factor_digit p P x a u z k l hk hv hs
  have hn : (p : ℤ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
  rw [he, pow_succ, mul_dvd_mul_iff_left (pow_ne_zero k hn),
      ← ZMod.intCast_zmod_eq_zero_iff_dvd]
  simp

/-- If `P(x)` vanishes at depth `k` and `P'(x)` has exact valuation `l`,
exactly one of the `p` child digits passes depth `k+1`. The digit uses the
canonical integer representative of its residue class. -/
theorem existsUnique_lift_digit (p : ℕ) [Fact p.Prime] (P : ℤ[X]) (x : ℤ)
    (k l : ℕ) (hk : 2*l + 1 ≤ k) (hv : (p : ℤ)^k ∣ P.eval x)
    (hs : (p : ℤ)^l ∣ P.derivative.eval x)
    (hexact : ¬ (p : ℤ)^(l+1) ∣ P.derivative.eval x) :
    ∃! t : ZMod p, (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l) * (t.val : ℤ)) := by
  obtain ⟨a, ha⟩ := hv
  obtain ⟨u, hu⟩ := hs
  have hunit : (u : ZMod p) ≠ 0 := by
    intro h
    obtain ⟨c, hc⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd u p).mp h
    apply hexact
    exact ⟨c, by rw [hu, hc, pow_succ]; ring⟩
  have digit (t : ZMod p) :
      (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l) * (t.val : ℤ)) ↔
        (a : ZMod p) + (u : ZMod p)*t = 0 := by
    simpa using next_depth_iff p P x a u (t.val : ℤ) k l hk ha hu
  refine ⟨-(a : ZMod p) / (u : ZMod p), (digit _).mpr ?_, ?_⟩
  · field_simp
    ring
  · intro t ht
    apply (eq_div_iff hunit).mpr
    linear_combination (digit t).mp ht

/-- The entire integer parent class passes at the previous depth. -/
theorem previous_depth_on_parent (p : ℤ) (P : ℤ[X]) (x z : ℤ) (k l : ℕ)
    (hk : 2*l + 1 ≤ k) (hv : p^k ∣ P.eval x) (hs : p^l ∣ P.derivative.eval x) :
    p^k ∣ P.eval (x + p^(k-l) * z) := by
  obtain ⟨a, ha⟩ := hv
  obtain ⟨u, hu⟩ := hs
  obtain ⟨c, he⟩ := factor_digit p P x a u z k l hk ha hu
  exact ⟨a + u*z + p*c, he⟩

/-- The passing integer parameters in the parent class form one complete
residue class of digits. This includes every representative of each digit. -/
theorem passing_residue_class (p : ℕ) [Fact p.Prime] (P : ℤ[X]) (x : ℤ)
    (k l : ℕ) (hk : 2*l + 1 ≤ k) (hv : (p : ℤ)^k ∣ P.eval x)
    (hs : (p : ℤ)^l ∣ P.derivative.eval x)
    (hexact : ¬ (p : ℤ)^(l+1) ∣ P.derivative.eval x) :
    ∃ t : ZMod p, ∀ z : ℤ,
      (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l)*z) ↔ (z : ZMod p) = t := by
  obtain ⟨t, ht, ht_unique⟩ := existsUnique_lift_digit p P x k l hk hv hs hexact
  obtain ⟨a, ha⟩ := hv
  obtain ⟨u, hu⟩ := hs
  refine ⟨t, fun z => ?_⟩
  have same : (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l)*z) ↔
      (p : ℤ)^(k+1) ∣ P.eval (x + (p : ℤ)^(k-l)*((z : ZMod p).val : ℤ)) := by
    rw [next_depth_iff p P x a u z k l hk ha hu,
        next_depth_iff p P x a u _ k l hk ha hu]
    simp
  rw [same]
  exact ⟨fun hz => ht_unique _ hz, fun hz => hz ▸ ht⟩

end FactorialShell
