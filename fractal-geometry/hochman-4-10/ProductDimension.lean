import HochmanAudit

/-! A self-contained lower bound for the Hausdorff dimension of the product.
Split each block of nine binary digits into five ternary places and four
quaternary places. Recovering the binary real is Hölder with exponent 9/8.
Its range contains the unit interval. This gives the strict inequality
required in Hochman's problem, without assuming a Cantor dimension formula. -/

open Set MeasureTheory CantorSums
open scoped NNReal ENNReal Topology MeasureTheory InnerProductSpace

namespace HochmanAudit

private theorem first_gap {b : ℕ} (hb : 2 < b) (u v : ℕ → Fin b)
    (hu : ∀ i, (u i).val ≤ 1) (hv : ∀ i, (v i).val ≤ 1)
    {n : ℕ} (before : ∀ i < n, u i = v i) (apart : u n ≠ v n) :
    1 / (2 * (b : ℝ)^(n+1)) ≤ |Real.ofDigits u - Real.ofDigits v| := by
  let D := (b : ℝ)^(n+1)
  have hbR : 2 < (b : ℝ) := by exact_mod_cast hb
  have hb3 : (3 : ℝ) ≤ b := by exact_mod_cast (show 3 ≤ b by omega)
  have hD : 0 < D := by dsimp [D]; positivity
  let T (w : ℕ → Fin b) := Real.ofDigits (fun i => w (i+(n+1)))
  have ht (w : ℕ → Fin b) (hw : ∀ i, (w i).val ≤ 1) : 0 ≤ T w ∧ T w ≤ 1/2 := by
    have hmem : T w ∈ digitSet b 1 :=
      ⟨fun i => w (i+(n+1)), fun i => hw _, rfl⟩
    obtain ⟨hl, hr⟩ := digitSet_bounds (by omega : 1 < b) hmem
    refine ⟨hl, hr.trans ?_⟩
    unfold hullLength
    rw [Nat.cast_one, div_le_iff₀ (by linarith : 0 < (b : ℝ)-1)]
    linarith
  have common : ∑ i ∈ Finset.range n, Real.ofDigitsTerm u i =
      ∑ i ∈ Finset.range n, Real.ofDigitsTerm v i := by
    refine Finset.sum_congr rfl fun i hi => ?_
    simp only [Real.ofDigitsTerm, before i (Finset.mem_range.mp hi)]
  have split : D * (Real.ofDigits u - Real.ofDigits v) =
      (u n).val - ((v n).val : ℝ) + T u - T v := by
    rw [Real.ofDigits_eq_sum_add_ofDigits u (n+1),
        Real.ofDigits_eq_sum_add_ofDigits v (n+1),
        Finset.sum_range_succ, Finset.sum_range_succ, common]
    change D * ((_ + ((u n).val : ℝ) * D⁻¹ + D⁻¹ * T u) -
      (_ + ((v n).val : ℝ) * D⁻¹ + D⁻¹ * T v)) = _
    field_simp [hD.ne']
    ring
  have hd : (u n).val ≠ (v n).val := fun h => apart (Fin.ext h)
  have half : (1/2 : ℝ) ≤ |D * (Real.ofDigits u - Real.ofDigits v)| := by
    obtain h | h := lt_or_gt_of_ne hd
    · have step : ((u n).val : ℝ) + 1 ≤ (v n).val := by exact_mod_cast (Nat.succ_le_of_lt h)
      refine le_trans ?_ (neg_le_abs _)
      linarith [split, (ht u hu).2, (ht v hv).1]
    · have step : ((v n).val : ℝ) + 1 ≤ (u n).val := by exact_mod_cast (Nat.succ_le_of_lt h)
      refine le_trans ?_ (le_abs_self _)
      linarith [split, (ht u hu).1, (ht v hv).2]
  rw [abs_mul, abs_of_pos hD] at half
  change 1 / (2*D) ≤ _
  apply (div_le_iff₀ (by positivity)).2
  nlinarith only [half]

private abbrev Bits := ℕ → Fin 2
private def leftIndex (i : ℕ) := 9*(i/5) + i%5
private def rightIndex (i : ℕ) := 9*(i/4) + 5 + i%4

private def leftWord (w : Bits) (i : ℕ) : Fin 3 := Fin.castLE (by decide) (w (leftIndex i))
private def rightWord (w : Bits) (i : ℕ) : Fin 4 := Fin.castLE (by decide) (w (rightIndex i))

private noncomputable def code (w : Bits) : ℂ :=
  ⟨Real.ofDigits (leftWord w), Real.ofDigits (rightWord w)⟩

private theorem leftBound (w : Bits) (i : ℕ) : (leftWord w i).val ≤ 1 :=
  Nat.le_of_lt_succ (w (leftIndex i)).isLt
private theorem rightBound (w : Bits) (i : ℕ) : (rightWord w i).val ≤ 1 :=
  Nat.le_of_lt_succ (w (rightIndex i)).isLt

private theorem code_subset : range code ⊆ dust := by
  rintro _ ⟨w, rfl⟩
  exact ⟨⟨_, leftBound w, rfl⟩, ⟨_, rightBound w, rfl⟩⟩

private theorem block_gap {u v : Bits} {n : ℕ} (before : ∀ i < n, u i = v i) (apart : u n ≠ v n) :
    1 / (2 * (256 : ℝ)^(n/9+1)) ≤ dist (code u) (code v) := by
  by_cases left : n%9 < 5
  · let i := 5*(n/9) + n%9
    have hi : leftIndex i = n := by dsimp [i, leftIndex]; omega
    have hbefore : ∀ k < i, leftWord u k = leftWord v k := by
      intro k hk
      have hp : leftIndex k < n := by dsimp [i] at hk; dsimp [leftIndex]; omega
      simp only [leftWord, before _ hp]
    have hdiff : leftWord u i ≠ leftWord v i := by
      intro h
      apply apart
      apply Fin.ext
      have he := congrArg Fin.val h
      change (u (leftIndex i)).val = (v (leftIndex i)).val at he
      rwa [hi] at he
    have hs : (3 : ℝ)^(i+1) ≤ 256^(n/9+1) := calc
      _ ≤ (3 : ℝ)^(5*(n/9+1)) := pow_le_pow_right₀ (by norm_num) (by dsimp [i]; omega)
      _ = (243 : ℝ)^(n/9+1) := by rw [pow_mul]; norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) (by norm_num) _
    refine (one_div_le_one_div_of_le (by positivity) (mul_le_mul_of_nonneg_left hs (by norm_num))).trans ?_
    refine (first_gap (b := 3) (by decide) _ _ (leftBound u) (leftBound v) hbefore hdiff).trans ?_
    simpa only [Complex.dist_eq, Complex.sub_re, code] using Complex.abs_re_le_norm (code u - code v)
  · let i := 4*(n/9) + (n%9-5)
    have hi : rightIndex i = n := by dsimp [i, rightIndex]; omega
    have hbefore : ∀ k < i, rightWord u k = rightWord v k := by
      intro k hk
      have hp : rightIndex k < n := by dsimp [i] at hk; dsimp [rightIndex]; omega
      simp only [rightWord, before _ hp]
    have hdiff : rightWord u i ≠ rightWord v i := by
      intro h
      apply apart
      apply Fin.ext
      have he := congrArg Fin.val h
      change (u (rightIndex i)).val = (v (rightIndex i)).val at he
      rwa [hi] at he
    have hs : (4 : ℝ)^(i+1) ≤ 256^(n/9+1) := calc
      _ ≤ (4 : ℝ)^(4*(n/9+1)) := pow_le_pow_right₀ (by norm_num) (by dsimp [i]; omega)
      _ = (256 : ℝ)^(n/9+1) := by rw [pow_mul]; norm_num
    refine (one_div_le_one_div_of_le (by positivity) (mul_le_mul_of_nonneg_left hs (by norm_num))).trans ?_
    refine (first_gap (b := 4) (by decide) _ _ (rightBound u) (rightBound v) hbefore hdiff).trans ?_
    simpa only [Complex.dist_eq, Complex.sub_im, code] using Complex.abs_im_le_norm (code u - code v)

private theorem first_difference {u v : Bits} (h : u ≠ v) :
    ∃ n, (∀ i < n, u i = v i) ∧ u n ≠ v n := by
  classical
  have hex : ∃ n, u n ≠ v n := by
    by_contra! H
    exact h (funext H)
  exact ⟨Nat.find hex, fun i hi => not_ne_iff.mp (Nat.find_min hex hi), Nat.find_spec hex⟩

private theorem code_injective : Function.Injective code := by
  intro u v he
  by_contra hn
  obtain ⟨n, hbefore, hdiff⟩ := first_difference hn
  have h := block_gap hbefore hdiff
  rw [he, dist_self] at h
  exact (not_le_of_gt (by positivity)) h

private noncomputable def exponent : ℝ≥0 := 9/8
private noncomputable def constant : ℝ≥0 := (512 : ℝ≥0) ^ (exponent : ℝ)
private noncomputable def decode (z : ℂ) : ℝ := Real.ofDigits (Function.invFun code z)

private theorem decode_code (u : Bits) : decode (code u) = Real.ofDigits u := by
  rw [decode, Function.leftInverse_invFun code_injective u]

private theorem code_estimate (u v : Bits) :
    dist (Real.ofDigits u) (Real.ofDigits v) ≤
      (constant : ℝ) * (dist (code u) (code v)) ^ (exponent : ℝ) := by
  have hexp : (exponent : ℝ) = 9/8 := by norm_num [exponent]
  have hc : (constant : ℝ) = (512 : ℝ) ^ (9/8 : ℝ) := by simp [constant, hexp]
  rw [hexp, hc]
  by_cases he : u = v
  · subst v
    simp
  obtain ⟨n, hbefore, hdiff⟩ := first_difference he
  let t := n / 9
  have hgap := block_gap hbefore hdiff
  change 1 / (2 * (256 : ℝ)^(t+1)) ≤ _ at hgap
  have hsmall : ((2 : ℝ)^(8*t))⁻¹ ≤ 512 * dist (code u) (code v) := by
    rw [pow_mul]
    norm_num
    rw [pow_succ] at hgap
    rw [div_le_iff₀ (by positivity)] at hgap
    rw [← one_div, div_le_iff₀ (by positivity)]
    nlinarith only [hgap]
  have ht : (dist (Real.ofDigits u) (Real.ofDigits v)) ≤ ((2 : ℝ)^(9*t))⁻¹ := by
    rw [Real.dist_eq]
    exact (Real.abs_ofDigits_sub_ofDigits_le hbefore).trans
      (inv_anti₀ (by positivity) (pow_le_pow_right₀ (by norm_num) (by dsimp [t]; omega)))
  refine ht.trans ?_
  rw [← Real.mul_rpow (by norm_num : (0 : ℝ) ≤ 512) dist_nonneg]
  have hp : (2 : ℝ) ^ (9*t) = ((2 : ℝ)^(8*t)) ^ (9/8 : ℝ) := by
    rw [← Real.rpow_natCast, ← Real.rpow_natCast (2 : ℝ) (8*t), ← Real.rpow_mul (by norm_num)]
    congr 1
    push_cast
    ring
  rw [hp, ← Real.inv_rpow (by positivity)]
  exact Real.rpow_le_rpow (by positivity) hsmall (by norm_num)

private theorem decode_holder : HolderOnWith constant exponent decode (range code) := by
  rintro _ ⟨u, rfl⟩ _ ⟨v, rfl⟩
  rw [decode_code, decode_code, edist_nndist, edist_nndist,
    ← ENNReal.coe_rpow_of_nonneg _ exponent.coe_nonneg, ← ENNReal.coe_mul, ENNReal.coe_le_coe]
  apply NNReal.coe_le_coe.mp
  simpa only [NNReal.coe_mul, NNReal.coe_rpow, ← dist_nndist] using code_estimate u v

theorem product_dimension_lower : (9/8 : ℝ≥0∞) ≤ dimH dust := by
  have hit : Icc (0 : ℝ) 1 ⊆ decode '' range code := by
    intro x hx
    obtain ⟨w, _, hw⟩ := Real.ofDigits_SurjOn (b := 2) (by decide) hx
    exact ⟨code w, ⟨w, rfl⟩, (decode_code w).trans hw⟩
  have hI : dimH (Icc (0 : ℝ) 1) = 1 := by
    rw [Real.dimH_of_nonempty_interior (by rw [interior_Icc]; exact ⟨1/2, by norm_num⟩)]
    simp
  have hr : 0 < exponent := by norm_num [exponent]
  have hd := (dimH_mono hit).trans (decode_holder.dimH_image_le hr)
  rw [hI] at hd
  have hb := (ENNReal.le_div_iff_mul_le (b := (exponent : ℝ≥0∞))
    (Or.inl (ENNReal.coe_ne_zero.mpr hr.ne')) (Or.inl ENNReal.coe_ne_top)).mp hd
  have hcoe : (↑exponent : ℝ≥0∞) = 9/8 := by
    unfold exponent
    rw [ENNReal.coe_div (by norm_num)]
    norm_num
  rw [one_mul, hcoe] at hb
  exact hb.trans (dimH_mono code_subset)

theorem counterexample :
    Irrational (Real.log 3 / Real.log 4) ∧
    (∀ b ∈ ({3, 4} : Set ℕ), IsClosed (digitSet b 1) ∧ digitSet b 1 ⊆ Icc (0 : ℝ) 1 ∧
      (fun x : ℝ => Int.fract (b*x)) '' digitSet b 1 = digitSet b 1) ∧
    1 < dimH dust ∧
    ∃ s : ℝ, 1 < s ∧ s < 2 ∧ (ℝ ∙ direction s) ≠ (ℝ ∙ (1 : ℂ)) ∧
      (ℝ ∙ direction s) ≠ (ℝ ∙ Complex.I) ∧ μH[1] ((ℝ ∙ direction s).starProjection '' dust) = 0 := by
  obtain ⟨s, hs, ht, hnull⟩ := exists_oblique_null_projection
  obtain ⟨horiz, vert⟩ := direction_nonaxis (s := s) (by linarith)
  refine ⟨log_ratio_irrational, ?_, lt_of_lt_of_le ?_ product_dimension_lower,
    s, hs, ht, horiz, vert, hnull⟩
  · intro b hb
    have : b = 3 ∨ b = 4 := by simpa using hb
    exact invariant_factor (by omega)
  · have h : ((1 : ℝ≥0) : ℝ≥0∞) < ((9/8 : ℝ≥0) : ℝ≥0∞) :=
      ENNReal.coe_lt_coe.mpr (by norm_num)
    simpa [ENNReal.coe_div (by norm_num : (8 : ℝ≥0) ≠ 0)] using h

#print axioms product_dimension_lower
#print axioms counterexample

end HochmanAudit
