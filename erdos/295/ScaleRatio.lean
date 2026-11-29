import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog

namespace Erdos295.ScaleRatio

noncomputable def scale (X x : ℝ) := x * (1 + Real.log (X / x))

theorem scale_strict (X x y : ℝ) (hx : 0 ≤ x) (hxy : x < y) (hyX : y ≤ X) :
    scale X x < scale X y := by
  let L := 1 + Real.log (X / y)
  have hy := hx.trans_lt hxy
  have hX := hy.trans_le hyX
  have hL : 1 ≤ L := by
    have h := Real.log_nonneg ((one_le_div hy).mpr hyX)
    dsimp [L]
    linarith
  rcases eq_or_lt_of_le hx with hz | hx
  · subst x
    have h := mul_pos hy (zero_lt_one.trans_le hL)
    simpa [scale, L] using h
  let R := y / x
  have hR : 1 < R := (one_lt_div hx).mpr hxy
  have hlog := Real.log_lt_sub_one_of_pos (zero_lt_one.trans hR) hR.ne'
  have lower : scale X x = x * (L + Real.log R) := by
    have eq : X / x = (X / y) * (y / x) := by field_simp
    rw [scale, eq, Real.log_mul (div_pos hX hy).ne' (div_pos hy hx).ne']
    dsimp [L, R]
    ring
  rw [lower]
  calc
    _ < x * (R * L) := by
      apply mul_lt_mul_of_pos_left _ hx
      nlinarith only [hlog, mul_nonneg (sub_nonneg.mpr hR.le) (sub_nonneg.mpr hL)]
    _ = scale X y := by dsimp [R, scale, L]; field_simp

/-- The ratio estimate before saturating the inverse. The representation
of F as x (1+log(X/x)) is valid on the positive interval. -/
theorem ratio (X x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) (hyX : y ≤ X) :
    y / x ≤ 4 * (scale X y / scale X x) ^ 2 := by
  let R := y / x
  let L := 1 + Real.log (X / y)
  have hy : 0 < y := hx.trans_le hxy
  have hX : 0 < X := hy.trans_le hyX
  have hR : 1 ≤ R := (one_le_div hx).mpr hxy
  have hr : 0 < R := zero_lt_one.trans_le hR
  have hL : 1 ≤ L := by
    have h := Real.log_nonneg ((one_le_div hy).mpr hyX)
    dsimp [L]
    linarith
  have hlog := Real.log_nonneg hR
  have lower : scale X x = x * (L + Real.log R) := by
    have eq : X / x = (X / y) * (y / x) := by field_simp
    rw [scale, eq, Real.log_mul (div_pos hX hy).ne' hr.ne']
    dsimp [L, R]
    ring
  have hscale : 0 < scale X x := by
    rw [lower]
    exact mul_pos hx (by linarith)
  have root := Real.sqrt_nonneg R
  have logBound : 1 + Real.log R ≤ 2 * Real.sqrt R := by
    have h := Real.log_le_sub_one_of_pos (Real.sqrt_pos.2 hr)
    rw [Real.log_sqrt hr.le] at h
    linarith
  have aux : Real.sqrt R * (L + Real.log R) ≤ 2 * R * L := calc
    _ ≤ Real.sqrt R * (L + L * Real.log R) := by
      apply mul_le_mul_of_nonneg_left _ root
      nlinarith [mul_nonneg (sub_nonneg.mpr hL) hlog]
    _ = (Real.sqrt R * L) * (1 + Real.log R) := by ring
    _ ≤ (Real.sqrt R * L) * (2 * Real.sqrt R) :=
      mul_le_mul_of_nonneg_left logBound (mul_nonneg root (by linarith))
    _ = 2 * (Real.sqrt R)^2 * L := by ring
    _ = 2 * R * L := by rw [Real.sq_sqrt hr.le]
  have comp : Real.sqrt R ≤ 2 * (scale X y / scale X x) := by
    rw [← mul_div_assoc]
    apply (le_div_iff₀ hscale).mpr
    rw [lower]
    change Real.sqrt R * (x * (L + Real.log R)) ≤ 2 * (y * L)
    calc
      _ = x * (Real.sqrt R * (L + Real.log R)) := by ring
      _ ≤ x * (2 * R * L) := mul_le_mul_of_nonneg_left aux hx.le
      _ = 2 * (y * L) := by dsimp [R]; field_simp
  change R ≤ _
  nlinarith only [mul_self_le_mul_self root comp, Real.sq_sqrt hr.le]

private theorem min_ratio (u v X : ℝ) (hu : 0 < u) (huv : u ≤ v) (hX : 0 < X) :
    min v X / min u X ≤ v / u := by
  by_cases low : u ≤ X
  · rw [min_eq_left low]
    exact div_le_div_of_nonneg_right (min_le_left _ _) hu.le
  · have high : X ≤ u := le_of_not_ge low
    rw [min_eq_right (high.trans huv), min_eq_right high, div_self hX.ne']
    exact (one_le_div hu).mpr huv

/-- Equation (10) for any two ordered inverse values characterized by
F(x)=min(u,X) and F(y)=min(v,X). -/
theorem saturated_inverse_ratio (X u v x y : ℝ) (hu : 0 < u) (huv : u ≤ v)
    (hx : 0 < x) (hxX : x ≤ X) (hy : 0 < y) (hyX : y ≤ X)
    (fx : scale X x = min u X) (fy : scale X y = min v X) :
    y / x ≤ 4 * (v / u) ^ 2 := by
  have hX := hx.trans_le hxX
  have hxy : x ≤ y := by
    by_contra! bad
    have ordering := scale_strict X y x hy.le bad hxX
    rw [fx, fy] at ordering
    exact (not_lt_of_ge (min_le_min_right X huv)) ordering
  have h := ratio X x y hx hxy hyX
  rw [fx, fy] at h
  have nonneg : 0 ≤ min v X / min u X :=
    div_nonneg (le_min (hu.le.trans huv) hX.le) (le_min hu.le hX.le)
  have bound := mul_self_le_mul_self nonneg (min_ratio u v X hu huv hX)
  nlinarith only [bound, h]

private theorem scale_continuous {X : ℝ} (hX : 0 < X) : Continuous (scale X) := by
  have repr : scale X = fun x => x * (1 + Real.log X) - x * Real.log x := by
    funext x
    by_cases hx : x = 0
    · simp [scale, hx]
    · rw [scale, Real.log_div hX.ne' hx]
      ring
  rw [repr]
  exact (continuous_id.mul continuous_const).sub Real.continuous_mul_log

private theorem exists_scale (X u : ℝ) (hX : 0 < X) (hu : 0 < u) :
    ∃ x, 0 < x ∧ x ≤ X ∧ scale X x = min u X := by
  have clipped : min u X ∈ Set.Icc (scale X 0) (scale X X) := by
    simpa [scale, div_self hX.ne'] using
      (show min u X ∈ Set.Icc 0 X from ⟨le_min hu.le hX.le, min_le_right _ _⟩)
  obtain ⟨x, hx, hf⟩ :=
    intermediate_value_Icc hX.le (scale_continuous hX).continuousOn clipped
  refine ⟨x, lt_of_le_of_ne hx.1 ?_, hx.2, hf⟩
  rintro rfl
  simp only [scale, zero_mul] at hf
  exact (lt_min hu hX).ne hf

/-- The clipped inverse on the positive inputs used in the manuscript. -/
noncomputable def phi (X u : ℝ) (hX : 0 < X) (hu : 0 < u) : ℝ :=
  (exists_scale X u hX hu).choose

theorem phi_spec (X u : ℝ) (hX : 0 < X) (hu : 0 < u) :
    0 < phi X u hX hu ∧ phi X u hX hu ≤ X ∧
      scale X (phi X u hX hu) = min u X := (exists_scale X u hX hu).choose_spec

theorem phi_le_input (X u : ℝ) (hX : 0 < X) (hu : 0 < u) : phi X u hX hu ≤ u := by
  obtain ⟨hp, bound, eq⟩ := phi_spec X u hX hu
  have hlog := Real.log_nonneg ((one_le_div hp).mpr bound)
  calc
    _ ≤ scale X (phi X u hX hu) := by
      unfold scale
      nlinarith [mul_nonneg hp.le hlog]
    _ = min u X := eq
    _ ≤ _ := min_le_left _ _

/-- Equivalence used twice to transfer the pair rule (9) to real bin radii. -/
theorem below_cut (X u d : ℝ) (hX : 0 < X) (hu : 0 < u) (hd : 0 ≤ d) (hdX : d ≤ X) :
    scale X d ≤ u ↔ d ≤ phi X u hX hu := by
  obtain ⟨hp, hpX, fx⟩ := phi_spec X u hX hu
  have mono {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hbX : b ≤ X) :
      scale X a ≤ scale X b := by
    rcases eq_or_lt_of_le hab with h | h
    · exact le_of_eq (congrArg (scale X) h)
    · exact (scale_strict X a b ha h hbX).le
  have endpoint : scale X X = X := by simp [scale, hX.ne']
  constructor
  · intro low
    by_contra! bad
    have lower := scale_strict X _ _ hp.le bad hdX
    rw [fx] at lower
    have cap := (mono hd hdX (le_refl X)).trans endpoint.le
    exact (not_lt_of_ge (le_min low cap)) lower
  · intro low
    exact (mono hd low hpX).trans (fx.le.trans (min_le_left _ _))

/-- Inequality (10) with an actual inverse, for every positive u≤v. -/
theorem phi_ratio (X u v : ℝ) (hX : 0 < X) (hu : 0 < u) (huv : u ≤ v) :
    phi X v hX (hu.trans_le huv) / phi X u hX hu ≤ 4 * (v / u)^2 := by
  obtain ⟨hx, hxX, fx⟩ := phi_spec X u hX hu
  obtain ⟨hy, hyX, fy⟩ := phi_spec X v hX (hu.trans_le huv)
  exact saturated_inverse_ratio X u v _ _ hu huv hx hxX hy hyX fx fy

#print axioms phi_le_input
#print axioms phi_ratio
#print axioms below_cut

end Erdos295.ScaleRatio
