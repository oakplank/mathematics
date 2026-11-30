import Mathlib.Data.Nat.Choose.Factorization

/-!
Finite certificates for the best uniform two-factor coefficient in Erdős #400.
The witness is the unordered pair reported by Noam Elkies. The first theorem
tests the original factorial divisibility using mathlib's binary-splitting
implementation of factorial.
-/

namespace Erdos400.UniformConstant

theorem elkies_witness :
    Nat.factorial 230111 * Nat.factorial 294839 ∣ Nat.factorial 524928 := by
  native_decide

theorem elkies_excess : 230111 + 294839 = 524928 + 22 := by decide

/-- Legendre's sum, with the last nonzero power chosen by the integer logarithm. -/
def legendre (p n : ℕ) : ℕ :=
  ∑ i ∈ Finset.Ico 1 (Nat.log p n + 1), n / p ^ i

theorem legendre_eq {p n : ℕ} (hp : p.Prime) :
    legendre p n = n.factorial.factorization p :=
  (Nat.factorization_factorial hp (Nat.lt_succ_self _)).symm

/-- Cache the binary factorial exponents used repeatedly in the search. -/
private def binaryTable : Array ℕ := Array.ofFn (fun i : Fin 524951 ↦ legendre 2 i)

def exponent (p n : ℕ) : ℕ :=
  if h : p = 2 ∧ n < 524951 then
    binaryTable[n]'(by simpa [binaryTable] using h.2)
  else legendre p n

theorem exponent_eq (p n : ℕ) : exponent p n = legendre p n := by
  unfold exponent
  split
  · rename_i h
    simp [binaryTable, h.1]
  · rfl

def primes : List ℕ :=
  [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
   43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

theorem listed_primes : primes.all (fun p ↦ decide p.Prime) = true := by native_decide

/-- Necessary prime tests for the lcm condition on the entire row. -/
def rowOK (n r : ℕ) : Bool := primes.all fun p ↦
  p ^ (exponent p (n + r + 1) - exponent p n) ≤ n + r + 1

def pairOK (n r a : ℕ) : Bool := primes.all fun p ↦
  exponent p a + exponent p (n + r - a) ≤ exponent p n

theorem pairOK_of_dvd {n r a : ℕ}
    (h : a.factorial * (n + r - a).factorial ∣ n.factorial) :
    pairOK n r a = true := by
  apply List.all_eq_true.mpr
  intro p hp
  have prime : p.Prime := of_decide_eq_true (List.all_eq_true.mp listed_primes p hp)
  have hv := (Nat.factorization_le_iff_dvd
    (Nat.mul_ne_zero a.factorial_ne_zero (n+r-a).factorial_ne_zero)
    n.factorial_ne_zero).mpr h p
  simpa [exponent_eq, legendre_eq prime, Nat.factorization_mul
    a.factorial_ne_zero (n+r-a).factorial_ne_zero] using hv

/-- The lower endpoint follows from the power of two in (r+1)! and r ≤ n. -/
def low (r : ℕ) : ℕ := max 2 (max r (2 ^ legendre 2 (r + 1) - (r + 1)))

/-- Inclusive upper endpoints. The certificate below verifies every omitted excess. -/
def high : ℕ → ℕ
  | 2 => 3 | 3 => 6 | 4 => 10 | 5 => 19 | 6 => 36 | 8 => 120
  | 10 => 398 | 12 => 1318 | 13 => 2399 | 14 => 4365 | 22 => 524928
  | _ => 0

theorem endpoint_certificate :
    (List.range' 1 127).all (fun r ↦
      decide (524928 ^ r < (max (low r) (high r + 1)) ^ 22)) = true := by
  native_decide

def checkRow (n r : ℕ) : Bool :=
  !rowOK n r || (List.range' r ((n+r)/2+1-r)).all fun a ↦
    !pairOK n r a || decide (n = 524928 ∧ r = 22 ∧ a = 230111)

theorem finite_certificate :
    (List.range' 1 127).all (fun r ↦
      (List.range' (low r) (high r + 1 - low r)).all (fun n ↦ checkRow n r)) = true := by
  native_decide

/-- A primewise row bound implies the finite row filter. -/
theorem rowOK_of_prime_bounds {n r : ℕ}
    (h : ∀ p : ℕ, p.Prime →
      p ^ ((n + r + 1).factorial.factorization p - n.factorial.factorization p)
        ≤ n + r + 1) : rowOK n r = true := by
  apply List.all_eq_true.mpr
  intro p hp
  have prime : p.Prime := of_decide_eq_true (List.all_eq_true.mp listed_primes p hp)
  simpa [exponent_eq, legendre_eq prime] using h p prime

/-- Finite part of the uniform theorem, stated for factorial divisibility.
The two row hypotheses are provided by the general primewise row bound and
its binary corollary. Symmetry allows the convention `a ≤ b`. -/
theorem finite_exclusion {n r a b : ℕ} (hn : 2 ≤ n) (hr : 1 ≤ r)
    (hr' : r < 128) (hab : a ≤ b) (hs : a + b = n + r)
    (hd : a.factorial * b.factorial ∣ n.factorial)
    (hc : n ^ 22 ≤ 524928 ^ r)
    (hbin : 2 ^ legendre 2 (r+1) ≤ n+r+1)
    (hrow : rowOK n r = true) :
    n = 524928 ∧ r = 22 ∧ a = 230111 ∧ b = 294839 := by
  have hb : b ≤ n := by
    by_contra! h
    have hf := Nat.factorial_lt_of_lt (n := n) (m := b) (by omega) h
    have hbD : b.factorial ∣ n.factorial := dvd_trans (dvd_mul_left _ _) hd
    exact (not_lt_of_ge (Nat.le_of_dvd n.factorial_pos hbD)) hf
  have hlo : low r ≤ n := by
    unfold low
    omega
  have hrMem : r ∈ List.range' 1 127 := List.mem_range'_1.mpr (by omega)
  have hend := of_decide_eq_true (List.all_eq_true.mp endpoint_certificate r hrMem)
  have hhi : n ≤ high r := by
    by_contra! h
    have hmax : max (low r) (high r + 1) ≤ n := by omega
    have hp := Nat.pow_le_pow_left hmax 22
    omega
  have hnMem : n ∈ List.range' (low r) (high r + 1 - low r) :=
    List.mem_range'_1.mpr (by omega)
  have haMem : a ∈ List.range' r ((n+r)/2+1-r) := List.mem_range'_1.mpr (by omega)
  have hsplit : n + r - a = b := by omega
  have hpair := pairOK_of_dvd (n := n) (r := r) (a := a) (by simpa [hsplit] using hd)
  have hall := List.all_eq_true.mp (List.all_eq_true.mp finite_certificate r hrMem) n hnMem
  simp only [checkRow, hrow, Bool.not_true, Bool.false_or] at hall
  have ha := List.all_eq_true.mp hall a haMem
  simp [hpair] at ha
  omega

end Erdos400.UniformConstant
