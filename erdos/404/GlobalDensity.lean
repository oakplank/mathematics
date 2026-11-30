import Mathlib.Algebra.Polynomial.Taylor
import Mathlib.NumberTheory.Padics.PadicIntegers
import Mathlib.Tactic

/-!
Two local steps of the one-tenth power proof. The final density estimate is
proved in the accompanying paper. It is not formalized in this file.
-/

open Polynomial

namespace FactorialDensity

private theorem taylor_two {R : Type*} [CommRing R] (P : R[X]) (x h : R) :
    ∃ c : R, P.eval (x+h) = P.eval x + P.derivative.eval x * h +
      ((taylor x P).coeff 2) * h^2 + c*h^3 := by
  let T := taylor x P
  have split (S : R[X]) :
      S.eval h = S.divX.eval h * h + S.coeff 0 := by
    simpa using (congrArg (eval h) (divX_mul_X_add S)).symm
  refine ⟨T.divX.divX.divX.eval h, ?_⟩
  rw [add_comm x h, ← taylor_eval]
  change T.eval h = _
  rw [split T, split T.divX, split T.divX.divX]
  simp only [coeff_divX]
  change (_ * h + (taylor x P).coeff 1) * h + (taylor x P).coeff 0 = _
  rw [taylor_coeff_zero, taylor_coeff_one]
  dsimp [T]
  ring

/-- The free polynomial represents the terms starting at index four, each
of which contains the three displayed factors after division by X+2. -/
noncomputable def reduced (b c : Bool) (W : ℤ[X]) : ℤ[X] :=
  1 + C (if b then (1 : ℤ) else 0) * (X+1) +
    C (if c then (1 : ℤ) else 0) * (X+1)*(X+3) + (X+1)*(X+3)*(X+4)*W

theorem anchor (b c : Bool) (W : ℤ[X]) :
    ¬ (8 : ℤ) ∣ (reduced b c W).eval (-4) := by
  cases b <;> cases c <;> norm_num [reduced]

/-- The finite anchor obstruction. A polynomial with 8-adically nonzero
anchor, a highly divisible value and slope on an even integer has an odd
quadratic Taylor coefficient there. -/
theorem curvature_at_even (P : ℤ[X]) (x : ℤ) (hx : 2 ∣ x)
    (ha : ¬ (8 : ℤ) ∣ P.eval (-4)) (hv : (8 : ℤ) ∣ P.eval x)
    (hs : (4 : ℤ) ∣ P.derivative.eval x) :
    ¬ (2 : ℤ) ∣ (taylor x P).coeff 2 := by
  intro hq
  obtain ⟨a, hx⟩ := hx
  obtain ⟨b, hb⟩ := hv
  obtain ⟨s, hs⟩ := hs
  obtain ⟨q, hq⟩ := hq
  obtain ⟨c, he⟩ := taylor_two P x (-4-x)
  rw [show x+(-4-x) = -4 by ring, hb, hs, hq, hx] at he
  apply ha
  refine ⟨b + s*(-2-a) + q*(-2-a)^2 + c*(-2-a)^3, ?_⟩
  rw [he]
  ring

theorem reduced_curvature (b c : Bool) (W : ℤ[X]) (x : ℤ) (hx : 2 ∣ x)
    (hv : (8 : ℤ) ∣ (reduced b c W).eval x)
    (hs : (4 : ℤ) ∣ (reduced b c W).derivative.eval x) :
    ¬ (2 : ℤ) ∣ (taylor x (reduced b c W)).coeff 2 :=
  curvature_at_even _ x hx (anchor b c W) hv hs

/-- A polynomial on the 2-adic integers scales distances by the norm of
its derivative when the increment is smaller than that derivative. -/
theorem local_distance (P : (ℤ_[2])[X]) (x h : ℤ_[2])
    (hsmall : ‖h‖ < ‖P.derivative.eval x‖) :
    ‖P.eval (x + h) - P.eval x‖ = ‖P.derivative.eval x‖ * ‖h‖ := by
  by_cases hzero : h = 0
  · simp [hzero]
  obtain ⟨c, he⟩ := exists_mul_sq_add_linear_part_eq_eval_add P x h
  have hpos : 0 < ‖h‖ := norm_pos_iff.mpr hzero
  have hlt : ‖c*h^2‖ < ‖P.derivative.eval x*h‖ := by
    simp only [norm_mul, norm_pow]
    calc
      ‖c‖ * ‖h‖^2 ≤ 1 * ‖h‖^2 := by
        exact mul_le_mul_of_nonneg_right (PadicInt.norm_le_one c) (sq_nonneg _)
      _ < ‖P.derivative.eval x‖ * ‖h‖ := by
        simpa [pow_two] using mul_lt_mul_of_pos_right hsmall hpos
  rw [← he, add_sub_cancel_right, PadicInt.norm_add_eq_max_of_ne (ne_of_lt hlt),
    max_eq_right hlt.le, norm_mul]

end FactorialDensity
