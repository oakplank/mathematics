import Mathlib.Tactic
import Mathlib.Order.Interval.Finset.Nat

namespace Erdos295.ProfilePacking

open Finset

/-- Integer distance at most the given radius, including the boundary. -/
def Near (x y r : ℕ) : Prop := x ≤ y + r ∧ y ≤ x + r

structure Stage where
  reach : ℕ
  childSpan : ℕ
  groupSum : ℕ → ℚ
  termCount : ℕ

/-- On the chosen universe of starts, matching higher sums and proximity
imply equality of the current group sum and a tighter pairwise span.
The groups appear in processing order, highest first. -/
def LocalRules (U : Finset ℕ) (higher : ℕ → ℕ → Prop) : List Stage → Prop
  | [] => True
  | g :: gs =>
    (∀ x ∈ U, ∀ y ∈ U, higher x y → Near x y g.reach →
      g.groupSum x = g.groupSum y ∧ Near x y g.childSpan) ∧
      LocalRules U (fun x y => higher x y ∧ g.groupSum x = g.groupSum y) gs

/-- Exact branching factors for integer buckets and base occupancy. -/
def capacity (D : ℕ) : List Stage → ℕ
  | [] => D + 1
  | g :: gs => (D / (g.reach + 1) + 1) * capacity g.childSpan gs

private theorem same_bucket {lo x y r : ℕ} (hx : lo ≤ x) (hy : lo ≤ y)
    (heq : (x - lo) / (r + 1) = (y - lo) / (r + 1)) : Near x y r := by
  have ex := Nat.mod_add_div (x - lo) (r + 1)
  have ey := Nat.mod_add_div (y - lo) (r + 1)
  rw [heq] at ex
  have mx := Nat.mod_lt (x - lo) (Nat.zero_lt_succ r)
  have my := Nat.mod_lt (y - lo) (Nat.zero_lt_succ r)
  simp only [Nat.succ_eq_add_one] at mx my
  unfold Near
  omega

/-- The finite family itself satisfies the capacity bound. The only
assumptions are the pair rule on its universe, agreement of higher sums
inside the family, and the starting span. No supplied cover is required. -/
theorem pack (U : Finset ℕ) (gs : List Stage) (higher : ℕ → ℕ → Prop)
    (rules : LocalRules U higher gs) (A : Finset ℕ) (sub : A ⊆ U)
    (agree : ∀ x ∈ A, ∀ y ∈ A, higher x y)
    (D : ℕ) (diam : ∀ x ∈ A, ∀ y ∈ A, Near x y D) :
    A.card ≤ capacity D gs := by
  classical
  induction gs generalizing higher A D with
  | nil =>
    by_cases ha : A.Nonempty
    · let lo := A.min' ha
      have subI : A ⊆ Icc lo (lo + D) := by
        intro x hx
        exact mem_Icc.mpr ⟨A.min'_le _ hx, (diam x hx lo (A.min'_mem ha)).1⟩
      have count := Finset.card_le_card subI
      rw [Nat.card_Icc] at count
      simp only [capacity]
      omega
    · simp [Finset.not_nonempty_iff_eq_empty.mp ha]
  | cons g gs ih =>
    by_cases ha : A.Nonempty
    · let lo := A.min' ha
      let idx := fun x : ℕ => (x - lo) / (g.reach + 1)
      let bins := Finset.range (D / (g.reach + 1) + 1)
      let bin := fun k : ℕ => A.filter (fun x => idx x = k)
      have maps : (A : Set ℕ).MapsTo idx (bins : Set ℕ) := by
        intro x hx
        have h := (diam x hx lo (A.min'_mem ha)).1
        have hoff : x - lo ≤ D := by omega
        exact Finset.mem_range.mpr (Nat.lt_succ_of_le (Nat.div_le_div_right hoff))
      have step (k : ℕ) (x : ℕ) (hx : x ∈ bin k) (y : ℕ) (hy : y ∈ bin k) :
          higher x y ∧ g.groupSum x = g.groupSum y ∧ Near x y g.childSpan := by
        obtain ⟨hxa, hxi⟩ := Finset.mem_filter.mp hx
        obtain ⟨hya, hyi⟩ := Finset.mem_filter.mp hy
        have old := agree x hxa y hya
        have close := same_bucket (lo := lo) (r := g.reach)
          (A.min'_le _ hxa) (A.min'_le _ hya) (hxi.trans hyi.symm)
        exact ⟨old, rules.1 x (sub hxa) y (sub hya) old close⟩
      have bound (k : ℕ) : (bin k).card ≤ capacity g.childSpan gs :=
        ih _ rules.2 (bin k) (fun x hx => sub (Finset.mem_filter.mp hx).1)
          (fun x hx y hy => ⟨(step k x hx y hy).1, (step k x hx y hy).2.1⟩)
          _ (fun x hx y hy => (step k x hx y hy).2.2)
      calc
        A.card = ∑ k ∈ bins, (bin k).card := Finset.card_eq_sum_card_fiberwise maps
        _ ≤ ∑ _k ∈ bins, capacity g.childSpan gs :=
          Finset.sum_le_sum (fun k _ => bound k)
        _ = capacity D (g :: gs) := by simp [bins, capacity]
    · simp [Finset.not_nonempty_iff_eq_empty.mp ha]

theorem profile_bound (U : Finset ℕ) (gs : List Stage)
    (rules : LocalRules U (fun _ _ => True) gs) (D : ℕ)
    (diam : ∀ x ∈ U, ∀ y ∈ U, Near x y D) : U.card ≤ capacity D gs :=
  pack U gs _ rules U (by rfl) (fun _ _ _ _ => trivial) D diam

#print axioms profile_bound

/-- The actual integer branch count is at most one plus the ratio of the
positive real scales in section 4, including when the radius is below 1. -/
theorem bins_le_real (D r : ℝ) (hD : 0 ≤ D) (hr : 0 < r) :
    ((⌊D⌋₊ / (⌊r⌋₊ + 1) + 1 : ℕ) : ℝ) ≤ 1 + D / r := by
  let n := ⌊D⌋₊ / (⌊r⌋₊ + 1)
  have hn : n * (⌊r⌋₊ + 1) ≤ ⌊D⌋₊ := Nat.div_mul_le_self _ _
  have hprod : (n : ℝ) * r ≤ D := calc
    _ ≤ (n : ℝ) * (⌊r⌋₊ + 1 : ℕ) := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      simpa using (Nat.lt_floor_add_one r).le
    _ ≤ (⌊D⌋₊ : ℝ) := by exact_mod_cast hn
    _ ≤ D := Nat.floor_le hD
  have h := (le_div_iff₀ hr).mpr hprod
  change ((n + 1 : ℕ) : ℝ) ≤ 1 + D / r
  push_cast
  linarith

/-- Assign a term count to each stage and charge the finite base separately. -/
def Costs (C base D : ℕ) : List Stage → Prop
  | [] => D + 1 ≤ base
  | g :: gs => D / (g.reach + 1) + 1 ≤ C ^ g.termCount ∧
      Costs C base g.childSpan gs

theorem capacity_le_of_costs (C base D : ℕ) (gs : List Stage)
    (h : Costs C base D gs) : capacity D gs ≤ C ^ (gs.map Stage.termCount).sum * base := by
  induction gs generalizing D with
  | nil => simpa [capacity, Costs] using h
  | cons g gs ih =>
    calc
      _ ≤ C ^ g.termCount * (C ^ (gs.map Stage.termCount).sum * base) :=
        Nat.mul_le_mul h.1 (ih _ h.2)
      _ = _ := by simp [pow_add, mul_assoc]

theorem profile_term_bound (U : Finset ℕ) (gs : List Stage) (C base D : ℕ)
    (rules : LocalRules U (fun _ _ => True) gs)
    (diam : ∀ x ∈ U, ∀ y ∈ U, Near x y D) (costs : Costs C base D gs) :
    U.card ≤ C ^ (gs.map Stage.termCount).sum * base :=
  (profile_bound U gs rules D diam).trans (capacity_le_of_costs C base D gs costs)

#print axioms bins_le_real
#print axioms profile_term_bound

end Erdos295.ProfilePacking
