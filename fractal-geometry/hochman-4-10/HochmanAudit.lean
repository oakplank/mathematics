import MissingInterval
import Mathlib.Topology.MetricSpace.HausdorffDimension
import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-! Independent checks of the hypotheses and the geometric conclusion of ICM Problem 4.10.
We identify the Euclidean plane with the complex numbers as a real inner product space. -/

open Set MeasureTheory CantorSums
open scoped ENNReal NNReal Topology MeasureTheory InnerProductSpace

namespace HochmanAudit

theorem bases_independent (n m : ℕ) (hm : 0 < m) : (3 : ℕ)^n ≠ 4^m := by
  intro h
  have he : Even ((4 : ℕ)^m) := Nat.even_pow.mpr ⟨by decide, hm.ne'⟩
  rw [← h] at he
  exact (by decide : ¬ Even (3 : ℕ)) (Nat.even_pow.mp he).1

theorem log_ratio_irrational : Irrational (Real.log 3 / Real.log 4) :=
  irrational_log_div_of_independent (p := 3) (q := 4) (by decide) (by decide)
    (fun n _ m hm => bases_independent n m hm)

theorem invariant_factor {b : ℕ} (hb : 2 < b) :
    IsClosed (digitSet b 1) ∧ digitSet b 1 ⊆ Icc (0 : ℝ) 1 ∧
    (fun x : ℝ => Int.fract (b * x)) '' digitSet b 1 = digitSet b 1 := by
  have hb' : 1 < b := by omega
  have hbr : 2 < (b : ℝ) := by exact_mod_cast hb
  have htop : hullLength b 1 < 1 := by
    unfold hullLength
    rw [Nat.cast_one]
    apply (div_lt_iff₀ (by linarith)).2
    linarith
  have bounds {x : ℝ} (hx : x ∈ digitSet b 1) : 0 ≤ x ∧ x < 1 :=
    ⟨(digitSet_bounds hb' hx).1, (digitSet_bounds hb' hx).2.trans_lt htop⟩
  refine ⟨(isCompact_digitSet b 1).isClosed, fun x hx => ⟨(bounds hx).1, (bounds hx).2.le⟩, ?_⟩
  ext y
  constructor
  · rintro ⟨x, hx, rfl⟩
    obtain ⟨j, t, ht, hj⟩ := digitSet_shift hb' hx 1
    rw [pow_one] at hj
    change Int.fract ((b : ℝ) * x) ∈ digitSet b 1
    rw [hj, Int.fract_intCast_add, Int.fract_eq_self.mpr (bounds ht)]
    exact ht
  · intro hy
    obtain ⟨u, hu, rfl⟩ := hy
    let v : ℕ → Fin b
      | 0 => ⟨0, by omega⟩
      | n + 1 => u n
    have hv : ∀ n, (v n).val ≤ 1 := by
      intro n
      cases n with
      | zero => exact Nat.zero_le 1
      | succ i => exact hu i
    have hpre : Real.ofDigits v = (b : ℝ)⁻¹ * Real.ofDigits u := by
      rw [Real.ofDigits_eq_sum_add_ofDigits v 1]
      simp [v, Real.ofDigitsTerm]
    refine ⟨Real.ofDigits v, ⟨v, hv, rfl⟩, ?_⟩
    change Int.fract ((b : ℝ) * Real.ofDigits v) = Real.ofDigits u
    rw [hpre, ← mul_assoc, mul_inv_cancel₀ (by linarith : (b : ℝ) ≠ 0), one_mul]
    exact Int.fract_eq_self.mpr (bounds ⟨u, hu, rfl⟩)

def dust : Set ℂ := {z | z.re ∈ digitSet 3 1 ∧ z.im ∈ digitSet 4 1}

theorem dust_eq_product :
    dust = (fun p : ℝ × ℝ => (⟨p.1, p.2⟩ : ℂ)) '' (digitSet 3 1 ×ˢ digitSet 4 1) := by
  ext z
  constructor
  · intro h
    exact ⟨(z.re, z.im), ⟨h.1, h.2⟩, by cases z; rfl⟩
  · rintro ⟨⟨x, y⟩, ⟨hx, hy⟩, rfl⟩
    exact ⟨hx, hy⟩

def direction (s : ℝ) : ℂ := ⟨1, s⟩

theorem direction_nonaxis {s : ℝ} (hs : s ≠ 0) :
    (ℝ ∙ direction s) ≠ (ℝ ∙ (1 : ℂ)) ∧ (ℝ ∙ direction s) ≠ (ℝ ∙ Complex.I) := by
  have hv : direction s ∈ ℝ ∙ direction s := Submodule.mem_span_singleton_self _
  constructor
  · intro heq
    rw [heq] at hv
    obtain ⟨r, hr⟩ := Submodule.mem_span_singleton.mp hv
    have hi := congrArg Complex.im hr
    apply hs
    simpa [direction, Complex.smul_im] using hi.symm
  · intro heq
    rw [heq] at hv
    obtain ⟨r, hr⟩ := Submodule.mem_span_singleton.mp hv
    have hr' := congrArg Complex.re hr
    simp [direction] at hr'

noncomputable def lineMap (s : ℝ) : ℝ →L[ℝ] ℂ :=
  (ContinuousLinearMap.id ℝ ℝ).smulRight ((‖direction s‖ ^ 2)⁻¹ • direction s)

theorem projection_point (s : ℝ) (z : ℂ) :
    (ℝ ∙ direction s).starProjection z = lineMap s (z.re + s * z.im) := by
  rw [Submodule.starProjection_singleton]
  have hi : inner ℝ (direction s) z = z.re + s * z.im := by
    rw [Complex.inner]
    simp [direction, Complex.mul_re, mul_comm]
  rw [hi]
  change ((z.re + s * z.im) / ‖direction s‖^2) • direction s =
    (z.re + s * z.im) • ((‖direction s‖^2)⁻¹ • direction s)
  rw [smul_smul, div_eq_mul_inv]

theorem projection_entire_set (s : ℝ) :
    (ℝ ∙ direction s).starProjection '' dust = lineMap s '' digitSum 3 1 4 1 s := by
  ext w
  constructor
  · rintro ⟨z, ⟨hx, hy⟩, rfl⟩
    exact ⟨_, ⟨z.re, hx, z.im, hy, rfl⟩, (projection_point s z).symm⟩
  · rintro ⟨_, ⟨x, hx, y, hy, rfl⟩, rfl⟩
    exact ⟨(⟨x, y⟩ : ℂ), ⟨hx, hy⟩, projection_point s _⟩

theorem null_orthogonal_projection {s : ℝ} (h : volume (digitSum 3 1 4 1 s) = 0) :
    μH[1] ((ℝ ∙ direction s).starProjection '' dust) = 0 := by
  rw [projection_entire_set]
  have hle := (lineMap s).lipschitz.hausdorffMeasure_image_le (d := 1) (by norm_num)
    (digitSum 3 1 4 1 s)
  rw [MeasureTheory.hausdorffMeasure_real, h, mul_zero] at hle
  exact nonpos_iff_eq_zero.mp hle

private noncomputable def readLine (s : ℝ) : ℂ →L[ℝ] ℝ := (‖direction s‖^2) • Complex.reCLM

private theorem readLine_lineMap (s t : ℝ) : readLine s (lineMap s t) = t := by
  have hn : direction s ≠ 0 := by
    intro h
    have hr := congrArg Complex.re h
    norm_num [direction] at hr
  change ‖direction s‖^2 * (t • ((‖direction s‖^2)⁻¹ • direction s)).re = t
  rw [Complex.smul_re, Complex.smul_re]
  change ‖direction s‖^2 * (t * ((‖direction s‖^2)⁻¹ * 1)) = t
  field_simp [norm_ne_zero_iff.mpr hn]

theorem projection_null_iff (s : ℝ) :
    μH[1] ((ℝ ∙ direction s).starProjection '' dust) = 0 ↔ volume (digitSum 3 1 4 1 s) = 0 := by
  refine ⟨fun h => ?_, null_orthogonal_projection⟩
  have recover : readLine s '' ((ℝ ∙ direction s).starProjection '' dust) = digitSum 3 1 4 1 s := by
    rw [projection_entire_set]
    ext z
    constructor
    · rintro ⟨_, ⟨t, ht, rfl⟩, rfl⟩
      rwa [readLine_lineMap]
    · intro hz
      exact ⟨lineMap s z, ⟨z, hz, rfl⟩, readLine_lineMap s z⟩
  have hle := (readLine s).lipschitz.hausdorffMeasure_image_le (d := 1) (by norm_num)
    ((ℝ ∙ direction s).starProjection '' dust)
  rw [recover, MeasureTheory.hausdorffMeasure_real, h, mul_zero] at hle
  exact nonpos_iff_eq_zero.mp hle

theorem denseGdelta_null_projection :
    Dense {s : Ioi (0 : ℝ) | μH[1] ((ℝ ∙ direction s.val).starProjection '' dust) = 0} ∧
    IsGδ {s : Ioi (0 : ℝ) | μH[1] ((ℝ ∙ direction s.val).starProjection '' dust) = 0} := by
  have heq : {s : Ioi (0 : ℝ) | μH[1] ((ℝ ∙ direction s.val).starProjection '' dust) = 0} =
      {s : Ioi (0 : ℝ) | volume (digitSum 3 1 4 1 s.val) = 0} :=
    Set.ext fun s => projection_null_iff s.val
  rw [heq]
  exact denseGdelta_null_three_four

theorem exists_oblique_null_projection :
    ∃ s : ℝ, 1 < s ∧ s < 2 ∧ μH[1] ((ℝ ∙ direction s).starProjection '' dust) = 0 := by
  let U := (fun s : Ioi (0 : ℝ) => s.val) ⁻¹' Ioo (1 : ℝ) 2
  have hopen : IsOpen U := isOpen_Ioo.preimage continuous_subtype_val
  have hne : U.Nonempty := ⟨⟨3 / 2, by norm_num⟩, by
    change (1 : ℝ) < 3 / 2 ∧ 3 / 2 < 2
    norm_num⟩
  obtain ⟨s, hs, hi⟩ := denseGdelta_null_three_four.1.exists_mem_open hopen hne
  exact ⟨s, hi.1, hi.2, null_orthogonal_projection hs⟩

#print axioms log_ratio_irrational
#print axioms invariant_factor
#print axioms projection_entire_set
#print axioms denseGdelta_null_projection
#print axioms exists_oblique_null_projection

end HochmanAudit
