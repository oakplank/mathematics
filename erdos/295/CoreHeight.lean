import Mathlib.Tactic

namespace Erdos295.CoreHeight

/-- A common product clears all denominators in a finite list,
including an empty list or a sum with cancellation. -/
theorem sum_den_dvd_prod (xs : List ℚ) :
    xs.sum.den ∣ (xs.map Rat.den).prod := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.sum_cons, List.map_cons, List.prod_cons]
    exact (Rat.add_den_dvd _ _).trans (Nat.mul_dvd_mul_left _ ih)

/-- Cost of absorbing a middle range of unit fractions in the core.
The input u already accounts for the edits at smaller denominators. -/
theorem absorb_middle (u : ℚ) (E T : ℕ) (hu : u.den ≤ E)
    (ys : List ℕ) (hy : ∀ y ∈ ys, 0 < y ∧ y ≤ T) :
    (u - (ys.map (fun y : ℕ => 1 / (y : ℚ))).sum).den ≤ E * T^ys.length := by
  let xs := ys.map (fun y : ℕ => 1 / (y : ℚ))
  have hden : xs.map Rat.den = ys := by
    simp only [xs, List.map_map]
    calc
      _ = ys.map (fun y => y) := List.map_congr_left (fun y h => by
        simp [one_div, (hy y h).1.ne'])
      _ = ys := List.map_id' ys
  have hpos : 0 < ys.prod := by
    apply List.prod_pos
    intro y h
    exact (hy y h).1
  have hbound := List.prod_le_pow_card ys T (fun y h => (hy y h).2)
  have hdiv := sum_den_dvd_prod xs
  rw [hden] at hdiv
  exact (Nat.le_of_dvd (Nat.mul_pos u.den_pos xs.sum.den_pos) (Rat.sub_den_dvd u xs.sum)).trans
    (Nat.mul_le_mul hu ((Nat.le_of_dvd hpos hdiv).trans hbound))

#print axioms sum_den_dvd_prod
#print axioms absorb_middle

/-- A nonzero reduced fraction cannot lie strictly between −1/B and
1/B when its denominator is at most B. -/
theorem zero_of_small (x : ℚ) (B : ℕ) (hd : x.den ≤ B) (hs : |x| * B < 1) :
    x = 0 := by
  have hdpos : (0 : ℚ) < x.den := by exact_mod_cast x.den_pos
  have hx : x * x.den = (x.num : ℚ) := (div_eq_iff hdpos.ne').mp x.num_div_den |>.symm
  have hab := congrArg abs hx
  rw [abs_mul, abs_of_pos hdpos] at hab
  have hlt : |(x.num : ℚ)| < 1 := by
    rw [← hab]
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left (by exact_mod_cast hd) (abs_nonneg x)) hs
  have hi : |x.num| < 1 := by exact_mod_cast hlt
  exact Rat.num_eq_zero.mp (by obtain ⟨h1, h2⟩ := abs_lt.mp hi; omega)

/-- In the local comparison, w is the difference of the edits and
lower tails, and d is the signed harmonic block difference. -/
theorem group_forcing (g g' w d : ℚ) (E P : ℕ) (hw : w.den ≤ E) (hd : d.den ≤ P)
    (balance : g - g' = w - d) (small : |g - g'| * (E * P : ℕ) < 1) :
    g = g' ∧ d.den ≤ E := by
  have he : (g - g').den ≤ E * P := by
    rw [balance]
    exact (Nat.le_of_dvd (Nat.mul_pos w.den_pos d.den_pos) (Rat.sub_den_dvd w d)).trans
      (Nat.mul_le_mul hw hd)
  have hz := zero_of_small (g - g') _ he small
  have hwd : w = d := sub_eq_zero.mp (balance.symm.trans hz)
  exact ⟨sub_eq_zero.mp hz, hwd ▸ hw⟩

#print axioms zero_of_small
#print axioms group_forcing

end Erdos295.CoreHeight
