import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

namespace Erdos295

/-- Each denominator list is Kyunghan Bae's October 2026 certificate.
Source: github.com/qorud02/erdos-295-k18, revision
f1edd92177bb2fda9910d802c2e4b018fb595d9b, certificates-extension.json. -/
def Valid (minimum terms : Nat) (xs : List Nat) : Prop :=
  xs.length = terms ∧ xs.head? = some minimum ∧ xs.Pairwise (· < ·) ∧
  (xs.map (fun d => (1 : Rat) / d)).sum = 1

def denominators18 : List Nat :=
  [18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 38, 39, 40, 43, 44, 45, 46, 48, 50, 52, 54, 63, 275, 14143068, 10457416992]

theorem upper18 : Valid 18 34 denominators18 := by
  unfold Valid
  decide +kernel

def denominators19 : List Nat :=
  [19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 38, 39, 40, 42, 43, 44, 45, 46, 48, 50, 52, 54, 55, 66, 70, 275, 14143068, 10457416992]

theorem upper19 : Valid 19 36 denominators19 := by
  unfold Valid
  decide +kernel

def denominators20 : List Nat :=
  [20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48, 50, 51, 52, 53, 54, 72, 9512, 316569706, 745735753538714400, 755732875917998385]

theorem upper20 : Valid 20 38 denominators20 := by
  unfold Valid
  decide +kernel

def denominators21 : List Nat :=
  [21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 44, 45, 46, 48, 49, 50, 52, 53, 54, 55, 56, 57, 58, 64, 3162192, 13244735025984, 60692489317197426150]

theorem upper21 : Valid 21 39 denominators21 := by
  unfold Valid
  decide +kernel

/-- Lowering the smaller denominator and preserving the product
can only increase the sum of the reciprocals. -/
theorem move_product {u a b : Rat} (hu : 0 < u) (ha : u ≤ a) (hb : a ≤ b) :
    1 / a + 1 / b ≤ 1 / u + u / (a * b) := by
  have a_pos : 0 < a := lt_of_lt_of_le hu ha
  have b_pos : 0 < b := lt_of_lt_of_le a_pos hb
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr (le_trans ha hb))]

theorem split_largest {d : Rat} (hd : 0 < d) :
    1 / d = 1 / (d + 1) + 1 / (d * (d + 1)) := by
  field_simp

#print axioms upper18
#print axioms upper19
#print axioms upper20
#print axioms upper21
#print axioms move_product
#print axioms split_largest

end Erdos295
