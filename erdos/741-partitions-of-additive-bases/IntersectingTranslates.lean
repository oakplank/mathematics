import Mathlib.Algebra.Group.Pointwise.Set.Basic
import Mathlib.Tactic.Abel

/-! The row-coloring step for the exact basis construction in Erdős problem 741. -/

open scoped Pointwise

namespace Erdos741

/-- If the differences of `D` cover an additive commutative group, adding `D`
to one of the two color classes covers the group. No finiteness is required. -/
theorem one_color_add_eq_univ {G : Type*} [AddCommGroup G]
    (D R : Set G) (hdiff : D - D = Set.univ) :
    R + D = Set.univ ∨ Rᶜ + D = Set.univ := by
  classical
  by_cases hred : R + D = Set.univ
  · exact Or.inl hred
  · right
    obtain ⟨u, hu⟩ : ∃ u : G, u ∉ R + D := by
      by_contra! hall
      exact hred (Set.eq_univ_of_forall hall)
    apply Set.eq_univ_of_forall
    intro v
    have huv : u - v ∈ D - D := by rw [hdiff]; exact Set.mem_univ _
    obtain ⟨d₁, hd₁, d₂, hd₂, heq⟩ := huv
    change d₁ - d₂ = u - v at heq
    have hblue : u - d₁ ∈ Rᶜ := by
      intro hr
      exact hu ⟨u - d₁, hr, d₁, hd₁, sub_add_cancel u d₁⟩
    refine ⟨u - d₁, hblue, d₂, hd₂, ?_⟩
    calc
      (u - d₁) + d₂ = u - (d₁ - d₂) := by abel
      _ = u - (u - v) := by rw [heq]
      _ = v := by abel

end Erdos741
