import Mathlib.Combinatorics.Enumerative.DoubleCounting
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.SplitIfs

/-! The incidence consequences of the eight-point geometric bound.
The input is the six rare edges, with exactly two endpoints each. The geometric
theorem supplies the two-vertex cover bound. This file checks the graph step. -/

namespace RarePairDegrees

open Finset
abbrev Vertex := Fin 10
abbrev Edge := Fin 6

def ends (I : Vertex → Finset Edge) (e : Edge) : Finset Vertex :=
  univ.filter fun v => e ∈ I v

def ofDegree (I : Vertex → Finset Edge) (d : ℕ) : Finset Vertex :=
  univ.filter fun v => (I v).card = d

structure Hypotheses (I : Vertex → Finset Edge) : Prop where
  twoEnds : ∀ e, (ends I e).card = 2
  cover : ∀ u v, u ≠ v → (I u ∪ I v).card ≤ 3

theorem cover_iff_three_remain (A B : Finset Edge) :
    (A ∪ B).card ≤ 3 ↔ 3 ≤ (univ \ (A ∪ B)).card := by
  rw [card_sdiff_of_subset (subset_univ _)]
  have small := Finset.card_le_univ (A ∪ B)
  simp at small ⊢
  omega

variable {I : Vertex → Finset Edge} (h : Hypotheses I)
include h

theorem degree_le_two (v : Vertex) : (I v).card ≤ 2 := by
  obtain ⟨w, hw⟩ := exists_ne v
  have h3 := (card_le_card (subset_union_left (s₁ := I v) (s₂ := I w))).trans
    (h.cover v w hw.symm)
  have missing : ∃ e : Edge, e ∉ I v := by
    by_contra! hall
    have full : I v = univ := eq_univ_of_forall hall
    rw [full] at h3
    norm_num at h3
  obtain ⟨e, he⟩ := missing
  have pos : 0 < (ends I e).card := by rw [h.twoEnds]; decide
  obtain ⟨u, hu⟩ := card_pos.mp pos
  have hue : e ∈ I u := (mem_filter.mp hu).2
  have huv : v ≠ u := by rintro rfl; exact he hue
  have incl : insert e (I v) ⊆ I v ∪ I u := by
    intro a ha
    rcases mem_insert.mp ha with rfl | ha
    · exact mem_union_right _ hue
    · exact mem_union_left _ ha
  have small := (card_le_card incl).trans (h.cover v u huv)
  rw [card_insert_of_notMem he] at small
  omega

theorem degree_two_share {u v : Vertex} (huv : u ≠ v)
    (hu : (I u).card = 2) (hv : (I v).card = 2) :
    (I u ∩ I v).Nonempty := by
  apply not_disjoint_iff_nonempty_inter.mp
  intro hd
  have a := h.cover u v huv
  rw [card_union_of_disjoint hd, hu, hv] at a
  omega

theorem degree_sum : ∑ v, (I v).card = 12 := by
  let r := fun (v : Vertex) (e : Edge) => e ∈ I v
  have above (v : Vertex) : (univ : Finset Edge).bipartiteAbove r v = I v := by
    ext e; simp [bipartiteAbove,r]
  have below (e : Edge) : ((univ : Finset Vertex).bipartiteBelow r e).card = 2 :=
    h.twoEnds e
  have both := sum_card_bipartiteAbove_eq_sum_card_bipartiteBelow
    (s := (univ : Finset Vertex)) (t := (univ : Finset Edge)) r
  simpa [above,below] using both

theorem degree_balance : (ofDegree I 2).card = (ofDegree I 0).card + 2 := by
  have add (v : Vertex) : (I v).card + (if (I v).card=0 then 1 else 0) =
      1 + (if (I v).card=2 then 1 else 0) := by
    have small := degree_le_two h v
    split_ifs <;> omega
  have summed := Finset.sum_congr (s₁ := (univ : Finset Vertex)) rfl (fun v _ => add v)
  simp only [sum_add_distrib, Finset.sum_boole, degree_sum h] at summed
  simp [ofDegree] at summed ⊢
  omega

theorem at_most_three_junctions : (ofDegree I 2).card ≤ 3 := by
  let J := ofDegree I 2
  by_cases empty : J = ∅
  · change J.card ≤ 3
    simp [empty]
  obtain ⟨v,hv⟩ := nonempty_iff_ne_empty.mpr empty
  have dv : (I v).card = 2 := (mem_filter.mp hv).2
  let others := fun e : Edge => (ends I e).erase v
  have one (e : Edge) (he : e ∈ I v) : (others e).card ≤ 1 := by
    have member : v ∈ ends I e := mem_filter.mpr ⟨mem_univ _,he⟩
    simp [others,card_erase_of_mem member,h.twoEnds]
  have sub : J.erase v ⊆ (I v).biUnion others := by
    intro w hw
    obtain ⟨hne,hwJ⟩ := mem_erase.mp hw
    have dw : (I w).card=2 := (mem_filter.mp hwJ).2
    obtain ⟨e,he⟩ := degree_two_share h hne.symm dv dw
    obtain ⟨heV,heW⟩ := mem_inter.mp he
    exact mem_biUnion.mpr ⟨e,heV,mem_erase.mpr ⟨hne,mem_filter.mpr ⟨mem_univ _,heW⟩⟩⟩
  have bound := (card_le_card sub).trans (card_biUnion_le_card_mul (I v) others 1 one)
  rw [card_erase_of_mem hv, dv] at bound
  change J.card ≤ 3
  omega

theorem degree_profiles :
    ((ofDegree I 2).card = 2 ∧ (ofDegree I 0).card = 0) ∨
    ((ofDegree I 2).card = 3 ∧ (ofDegree I 0).card = 1) := by
  have balance := degree_balance h
  have cap := at_most_three_junctions h
  omega

/-- Removing a degree-two point leaves four edges. No remaining point
is incident to two of them. Together with twoEnds these are four disjoint pairs. -/
theorem four_disjoint_after_deletion {v : Vertex} (hv : (I v).card = 2) :
    (univ \ I v).card = 4 ∧ ∀ w : Vertex, (I w \ I v).card ≤ 1 := by
  constructor
  · rw [card_sdiff_of_subset (subset_univ _), hv]
    decide
  · intro w
    by_cases same : w = v
    · subst w; simp
    have hd : Disjoint (I w \ I v) (I v) := disjoint_left.mpr
      (fun e he hve => (mem_sdiff.mp he).2 hve)
    have eq : (I w \ I v) ∪ I v = I v ∪ I w := by
      ext e; simp only [mem_union,mem_sdiff]; tauto
    have count := card_union_of_disjoint hd
    rw [eq, hv] at count
    have upper := h.cover v w (Ne.symm same)
    omega

#print axioms degree_profiles
#print axioms degree_two_share
#print axioms four_disjoint_after_deletion

end RarePairDegrees
