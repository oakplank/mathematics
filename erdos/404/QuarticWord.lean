import Mathlib.NumberTheory.Padics.Hensel
import Mathlib.NumberTheory.Padics.RingHoms
import Mathlib.NumberTheory.LegendreSymbol.QuadraticReciprocity
import Mathlib.Tactic

/-! The word supported at 0 and 4, and its two distinct double zeros over ℤ₁₁. -/

namespace Erdos404.QuarticWord

open Polynomial

def q {R : Type*} [CommRing R] (x : R) : R := x ^ 2 + 5 * x + 5

def word {R : Type*} [CommRing R] (x : R) : R :=
  1 + (x + 1) * (x + 2) * (x + 3) * (x + 4)

theorem identity {R : Type*} [CommRing R] (x : R) : word x = q x ^ 2 := by
  unfold word q
  ring

theorem factorial_pair (a : ℕ) :
    a.factorial + (a+4).factorial = a.factorial * (a^2+5*a+5)^2 := by
  simp [Nat.factorial_succ]
  ring

/-- At a root of q the coefficient of h² is (2x+5)² = 5. -/
theorem expansion {R : Type*} [CommRing R] {x : R} (root : q x = 0) (h : R) :
    word (x + h) = 5 * h ^ 2 + (4*x+10)*h^3 + h^4 := by
  rw [identity]
  unfold q at *
  linear_combination (x^2 + 5*x+5 + (4*x+10)*h + 6*h^2) * root

theorem all_roots_from_one {R : Type*} [CommRing R] [IsDomain R] {x : R}
    (hx : q x = 0) (y : R) : word y = 0 ↔ y = x ∨ y = -5-x := by
  rw [identity, sq_eq_zero_iff]
  have difference : q y - q x = (y-x)*(y+5+x) := by unfold q; ring
  rw [hx, sub_zero] at difference
  rw [difference, mul_eq_zero, sub_eq_zero]
  exact or_congr Iff.rfl ⟨fun hz => by linear_combination hz,
    fun hy => by linear_combination hy⟩

variable {p : ℕ} [Fact p.Prime]

private noncomputable def poly : Polynomial ℤ := X ^ 2 + 5*X + 5

private lemma eval_poly (z : ℤ_[p]) : poly.aeval z = q z := by
  simp [poly, q, map_ofNat]

private lemma eval_deriv (z : ℤ_[p]) : poly.derivative.aeval z = 2*z + 5 := by
  simp [poly, Polynomial.derivative_pow, Polynomial.derivative_mul, map_ofNat]

def HasTwoDoubleZeros (p : ℕ) [Fact p.Prime] : Prop :=
    ∃ x y : ℤ_[p], x ≠ y ∧ x ≠ -2 ∧ y ≠ -2 ∧
      (∀ h, word (x+h) = 5*h^2 + (4*x+10)*h^3 + h^4) ∧
      (∀ h, word (y+h) = 5*h^2 + (4*y+10)*h^3 + h^4) ∧ (5 : ℤ_[p]) ≠ 0

theorem of_simple_residue (r : ℕ) (root : p ∣ r^2+5*r+5)
    (simple : p.Coprime (2*r+5)) : HasTwoDoubleZeros p := by
  have unitDeriv : ‖2*(r : ℤ_[p])+5‖ = 1 := by
    exact_mod_cast (PadicInt.norm_natCast_eq_one_iff.mpr simple :
      ‖((2*r+5 : ℕ) : ℤ_[p])‖ = 1)
  have small : ‖q (r : ℤ_[p])‖ < 1 := by
    unfold q
    exact_mod_cast (PadicInt.norm_natCast_lt_one_iff.mpr root :
      ‖((r^2+5*r+5 : ℕ) : ℤ_[p])‖ < 1)
  have hensel : ‖poly.aeval (r : ℤ_[p])‖ < ‖poly.derivative.aeval (r : ℤ_[p])‖ ^ 2 := by
    simpa [eval_poly, eval_deriv, unitDeriv] using small
  obtain ⟨x, root, _, deriv, _⟩ := hensels_lemma hensel
  rw [eval_poly] at root
  rw [eval_deriv, eval_deriv] at deriv
  rw [unitDeriv] at deriv
  have root2 : q (-5-x) = 0 := by
    unfold q at *
    linear_combination root
  have nonanchor : ∀ z : ℤ_[p], q z = 0 → z ≠ -2 := by
    intro z hz eq
    rw [eq] at hz
    norm_num [q] at hz
  have pairs : x ≠ -5 - x := by
    intro collision
    have zero : 2*x+5=0 := by linear_combination collision
    rw [zero, norm_zero] at deriv
    norm_num at deriv
  exact ⟨x, -5-x, pairs, nonanchor _ root, nonanchor _ root2,
    expansion root, expansion root2, by norm_num⟩

private instance : Fact (Nat.Prime 11) := ⟨by decide⟩

theorem two_double_zeros : HasTwoDoubleZeros 11 :=
  of_simple_residue 1 (by decide) (by decide)

private instance : Fact (Nat.Prime 5) := ⟨by decide⟩

theorem split_primes (split : p % 5 = 1 ∨ p % 5 = 4) : HasTwoDoubleZeros p := by
  have oddp : p ≠ 2 := by rintro rfl; norm_num at split
  have not5 : p ≠ 5 := by rintro rfl; norm_num at split
  have notdiv : ∀ {n : ℕ}, Nat.Prime n → p ≠ n → ¬ p ∣ n := by
    intro n hn neq dv
    exact neq ((Nat.prime_dvd_prime_iff_eq Fact.out hn).mp dv)
  have two : (2 : ZMod p) ≠ 0 :=
    fun h => notdiv Nat.prime_two oddp ((ZMod.natCast_eq_zero_iff 2 p).mp h)
  have five : (5 : ZMod p) ≠ 0 :=
    fun h => notdiv (by decide : Nat.Prime 5) not5 ((ZMod.natCast_eq_zero_iff 5 p).mp h)
  have sqModFive : IsSquare (p : ZMod 5) := by
    rw [← ZMod.natCast_mod p 5]
    rcases split with h | h
    · rw [h]; exact ⟨1, by decide⟩
    · rw [h]; exact ⟨2, by decide⟩
  obtain ⟨s, hs⟩ :=
    (ZMod.exists_sq_eq_prime_iff_of_mod_four_eq_one (p := 5) (q := p) (by decide) oddp).mp sqModFive
  change (5 : ZMod p) = s*s at hs
  let z : ZMod p := (s-5)/2
  have dz : 2*z+5 = s := by dsimp [z]; field_simp; ring
  have qz : z^2+5*z+5 = 0 := by
    apply (mul_right_injective₀ (mul_ne_zero two two))
    change 2*2*(z^2+5*z+5) = 2*2*0
    rw [mul_zero]
    linear_combination (2*z+5+s)*dz - hs
  apply of_simple_residue z.val
  · apply (ZMod.natCast_eq_zero_iff _ _).mp
    simpa using qz
  · apply (Nat.Prime.coprime_iff_not_dvd (Fact.out : Nat.Prime p)).mpr
    intro dv
    have hz : 2*z+5 = 0 := by simpa using (ZMod.natCast_eq_zero_iff _ _).mpr dv
    rw [hz] at dz
    exact five (by simpa [← dz] using hs)

private theorem map_q {R S : Type*} [CommRing R] [CommRing S] (f : R →+* S) (x : R) :
    f (q x) = q (f x) := by simp [q, map_ofNat]

theorem root_multiplicity {x : ℤ_[p]} (hx : q x = 0) :
    (word (X : Polynomial ℤ_[p])).rootMultiplicity x = 2 := by
  let cofactor : Polynomial ℤ_[p] := (X + C (x+5)) ^ 2
  have polynomial_root : q (C x) = 0 := by rw [← map_q, hx, map_zero]
  have fac : q (X : Polynomial ℤ_[p]) = (X+C (x+5))*(X-C x) := by
    rw [map_add, map_ofNat]
    unfold q at *
    linear_combination polynomial_root
  have val : cofactor.eval x = 5 := by
    simp [cofactor]
    unfold q at hx
    linear_combination 4*hx
  have nz : cofactor ≠ 0 := by intro hz; rw [hz] at val; norm_num at val
  have notroot : ¬cofactor.IsRoot x := by change cofactor.eval x ≠ 0; rw [val]; norm_num
  rw [identity, fac, mul_pow, rootMultiplicity_mul_X_sub_C_pow (show cofactor ≠ 0 from nz),
    rootMultiplicity_eq_zero notroot, zero_add]

private lemma noRootTwo : ∀ t : ZMod 2, q t ≠ 0 := by decide
private lemma noRootTwentyFive : ∀ t : ZMod 25, q t ≠ 0 := by decide

theorem word_has_root_iff :
    (∃ x : ℤ_[p], word x = 0) ↔ p % 5 = 1 ∨ p % 5 = 4 := by
  constructor
  · rintro ⟨x, hx⟩
    have hq : q x = 0 := by simpa [identity] using hx
    have modRoot : q (PadicInt.toZMod x) = 0 := by
      rw [← map_q, hq, map_zero]
    have oddp : p ≠ 2 := by
      rintro rfl
      exact noRootTwo _ modRoot
    have not5 : p ≠ 5 := by
      rintro rfl
      have h25 : q (PadicInt.toZModPow 2 x) = 0 := by rw [← map_q, hq, map_zero]
      exact noRootTwentyFive _ h25
    have fiveSq : IsSquare (5 : ZMod p) := by
      refine ⟨2*(PadicInt.toZMod x)+5, ?_⟩
      unfold q at modRoot
      linear_combination -4*modRoot
    obtain ⟨s, hs⟩ :=
      (ZMod.exists_sq_eq_prime_iff_of_mod_four_eq_one (p := 5) (q := p) (by decide) oddp).mpr fiveSq
    have hpval := congrArg ZMod.val hs
    rw [ZMod.val_natCast] at hpval
    have possible : ∀ t : ZMod 5, (t*t).val = 0 ∨ (t*t).val = 1 ∨ (t*t).val = 4 := by decide
    have alternatives := possible s
    rw [← hpval] at alternatives
    rcases alternatives with bad | good
    · exact False.elim (not5 ((Nat.prime_dvd_prime_iff_eq (by decide : Nat.Prime 5)
          (Fact.out : Nat.Prime p)).mp (Nat.dvd_of_mod_eq_zero bad)).symm)
    · exact good
  · intro h
    obtain ⟨x, _, _, _, _, ex, _, _⟩ := split_primes h
    exact ⟨x, by simpa using ex 0⟩

#print axioms two_double_zeros
#print axioms root_multiplicity
#print axioms split_primes
#print axioms word_has_root_iff

end Erdos404.QuarticWord
