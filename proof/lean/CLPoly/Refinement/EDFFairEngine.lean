import CLPoly.Refinement.EDFRandom
import Mathlib.Algebra.Polynomial.Degree.Support
import Mathlib.Logic.Equiv.List

/-! A deterministic existence witness for the EDF sampler contract.
The state is the cursor in a single stream, independent of the input or prime.
No claim about a particular C++ pseudo-random generator is needed. -/

set_option autoImplicit false

namespace Refinement.StrictEDF.Fair

open CLPoly.Math Polynomial Generated.StrictEDF

private def request (i : ℕ) : ℕ × List ℕ :=
  (Encodable.decode i : Option (ℕ × List ℕ)).getD (0, [])

/-- Each requested block starts on a retry boundary relative to its own cursor. -/
private def aligned (i offset : ℕ) :=
  (request i).1 + max 1 (request i).2.length * offset

private def boundary : ℕ → ℕ
  | 0 => 0
  | i + 1 => aligned i (boundary i) + (request i).2.length + 1

private def start (i : ℕ) := aligned i (boundary i)

private theorem boundary_le (i : ℕ) : boundary i ≤ start i :=
  (Nat.le_mul_of_pos_left _ (show 0 < max 1 (request i).2.length by omega)).trans
    (Nat.le_add_left _ _)

private theorem before {i j : ℕ} (h : i < j) :
    start i + (request i).2.length < start j := by
  have hm : StrictMono boundary := strictMono_nat_of_lt_succ fun k => by
    change boundary k < start k + (request k).2.length + 1
    have := boundary_le k
    omega
  exact (hm.monotone (show i + 1 ≤ j from h)).trans (boundary_le j)

private def covers (n i : ℕ) := start i ≤ n ∧ n < start i + (request i).2.length

private noncomputable def stream (n : ℕ) : ℕ := by
  classical
  exact if h : ∃ i, covers n i then
    ((request h.choose).2[n - start h.choose]?).getD 0 else 0

private theorem read_block (i j : ℕ) (hj : j < (request i).2.length) :
    stream (start i + j) = (request i).2[j] := by
  have h : ∃ k, covers (start i + j) k := ⟨i, by unfold covers; omega⟩
  have he : h.choose = i := by
    obtain ⟨hl, hr⟩ := h.choose_spec
    rcases lt_trichotomy h.choose i with hlt | he | hgt
    · have := before hlt
      omega
    · exact he
    · have := before hgt
      omega
  rw [stream, dif_pos h, he, Nat.add_sub_cancel_left, List.getElem?_eq_getElem hj]
  rfl

private theorem hit (s : ℕ) (xs : List ℕ) (hx : 0 < xs.length) :
    ∃ t : ℕ, ∀ j (hj : j < xs.length), stream (s + xs.length * t + j) = xs[j] := by
  let i := Encodable.encode (s, xs)
  have hr : request i = (s, xs) := by simp [request, i]
  have hs : start i = s + xs.length * boundary i := by
    simp [start, aligned, hr, max_eq_right (show 1 ≤ xs.length from hx)]
  refine ⟨boundary i, fun j hj => ?_⟩
  rw [← hs]
  simpa only [hr] using read_block i j (by simpa [hr] using hj)

noncomputable def engine : RandomEngine ℕ where
  nextAdvance n p := ((stream n % p.toNat).toUInt64, n + 1)
  nextLt := by
    intro n p hp
    have h := Nat.mod_lt (stream n) (show 0 < p.toNat by simpa using hp)
    simp only [UInt64.lt_iff_toNat_lt, UInt64.toNat_ofNat', Nat.mod_eq_of_lt
      (lt_trans h p.toNat_lt_size)]
    exact h

private theorem draw_value (s : ℕ) (p : UInt64) (hp : 0 < p) :
    (engine.nextAdvance s p).1.toNat = stream s % p.toNat := by
  have h := Nat.mod_lt (stream s) (show 0 < p.toNat by simpa using hp)
  simp [engine, Nat.mod_eq_of_lt (lt_trans h p.toNat_lt_size)]

private theorem store_value (p c : UInt64) (hc : c < p) (i : ℕ) (acc : SparsePolyZp) :
    SparsePolyZp.toPoly p.toNat
      (if c != 0 then acc.push (⟨i⟩, Zp.ofInt c.toInt p) else acc) =
    SparsePolyZp.toPoly p.toNat acc + C (c.toNat : ZMod p.toNat) * X ^ i := by
  by_cases hz : c = 0
  · simp [hz]
  have hv : (Zp.ofInt c.toInt p).val.toNat = c.toNat := by
    simp only [Zp.ofInt, UInt64.toInt]
    rw [Int.emod_eq_of_lt]
    · change c.toNat.toUInt64.toNat = _
      simp
    · omega
    · exact_mod_cast hc
  rw [C_mul_X_pow_eq_monomial]
  simp [hz, SparsePolyZp.toPoly, listSum_append, Zp.toZMod, hv]

private theorem loop_spec (p : UInt64) (hp : 0 < p)
    (coeff : ℕ → ZMod p.toNat) (n s : ℕ) (idx : Int64) (acc : SparsePolyZp)
    (hidx : idx.toInt + 1 = n)
    (hread : ∀ i < n, ((engine.nextAdvance (s + (n - 1 - i)) p).1.toNat :
      ZMod p.toNat) = coeff i) :
    let out := _loop___upoly_random_0_ir engine s idx acc p p
    out.2.2 = s + n ∧ SparsePolyZp.toPoly p.toNat out.2.1 =
      SparsePolyZp.toPoly p.toNat acc +
        ∑ i ∈ Finset.range n, C (coeff i) * X ^ i := by
  induction n generalizing s idx acc with
  | zero =>
    have hn : ¬0 ≤ idx := by simp only [Int64.le_iff_toInt_le, Int64.toInt_zero]; omega
    simp [_loop___upoly_random_0_ir, hn]
  | succ n ih =>
    have hi : 0 ≤ idx := by simp only [Int64.le_iff_toInt_le, Int64.toInt_zero]; omega
    have hd : idx.toNatClampNeg = n := by unfold Int64.toNatClampNeg; omega
    let c := (engine.nextAdvance s p).1
    let next := if c != 0 then acc.push (⟨n⟩, Zp.ofInt c.toInt p) else acc
    have tail := ih (s + 1) (idx - 1) next
      (by rw [CheckedInt.decrement64_exact _ hi]; omega) (by
        intro i hi'
        rw [show s + 1 + (n - 1 - i) = s + (n + 1 - 1 - i) by omega]
        exact hread i (by omega))
    have hc : (c.toNat : ZMod p.toNat) = coeff n := by simpa [c] using hread n (by omega)
    dsimp only
    rw [_loop___upoly_random_0_ir]
    simp only [hi, ↓reduceDIte, hd]
    have hv : SparsePolyZp.toPoly p.toNat next +
        (∑ i ∈ Finset.range n, C (coeff i) * X ^ i) =
        SparsePolyZp.toPoly p.toNat acc +
          ∑ i ∈ Finset.range (n+1), C (coeff i) * X ^ i := by
      unfold next
      rw [store_value p c (engine.nextLt s p hp), hc, Finset.sum_range_succ]
      ac_rfl
    rw [← hv, show s + (n + 1) = s + 1 + n by omega]
    split <;> rename_i hb <;> simp only [next, c, hb, Bool.false_eq_true, ↓reduceIte] at tail ⊢ <;> exact tail

/-- The same number of draws is consumed even for a zero sample. -/
theorem sample_spec (p : UInt64) (hp : 0 < p) (degree : Int64)
    (hd : 0 < degree) (s : ℕ) (out : SparsePolyZp) (next : ℕ)
    (hrun : __upoly_random_raw_ir engine degree p s = .ok (out, next)) :
    next = s + degree.toNatClampNeg ∧
      SparsePolyZp.toPoly p.toNat out =
        ∑ i ∈ Finset.range degree.toNatClampNeg,
          C ((engine.nextAdvance (s + (degree.toNatClampNeg - 1 - i)) p).1.toNat :
            ZMod p.toNat) * X ^ i := by
  have hdi : 0 < degree.toInt := by simpa [Int64.lt_iff_toInt_lt] using hd
  have hstop : ¬degree ≤ 0 := by simpa [Int64.le_iff_toInt_le] using hdi
  have hge : 0 ≤ degree := by simpa [Int64.le_iff_toInt_le] using hdi.le
  simp only [__upoly_random_raw_ir, hp, hstop, ↓reduceIte, ↓reduceDIte,
    Except.ok.injEq, Prod.mk.injEq] at hrun
  rw [← hrun.1, ← hrun.2]
  simpa only [SparsePolyZp.toPoly, Array.toList_empty, listSum_nil, zero_add] using
    loop_spec p hp (fun i => ((engine.nextAdvance
      (s + (degree.toNatClampNeg - 1 - i)) p).1.toNat : ZMod p.toNat))
      degree.toNatClampNeg s (degree - 1) #[]
      (by rw [CheckedInt.decrement64_exact degree hge, Int64.toNatClampNeg]; omega)
      (fun _ _ => rfl)

/-- From every cursor, some whole retry block draws precisely the requested
polynomial. The block length is fixed by the input, including leading zeros. -/
theorem sample_hit (p : UInt64) (hp : 0 < p) (degree : Int64)
    (hd : 0 < degree) (s : ℕ) (r : (ZMod p.toNat)[X])
    (hr : r.natDegree < degree.toNatClampNeg) :
    ∃ t : ℕ, ∀ out next, __upoly_random_raw_ir engine degree p
        (s + degree.toNatClampNeg * t) = .ok (out, next) →
      SparsePolyZp.toPoly p.toNat out = r := by
  letI : NeZero p.toNat := ⟨by simpa using hp.ne'⟩
  let n := degree.toNatClampNeg
  let xs := List.ofFn (fun j : Fin n => (r.coeff (n - 1 - j.val)).val)
  have hx : xs.length = n := List.length_ofFn
  obtain ⟨t, ht⟩ := hit s xs (by rw [hx]; exact Nat.zero_lt_of_lt hr)
  refine ⟨t, fun out next hrun => ?_⟩
  rw [(sample_spec p hp degree hd _ out next hrun).2]
  refine Eq.trans ?_ (r.as_sum_range_C_mul_X_pow' hr).symm
  apply Finset.sum_congr rfl
  intro i hi
  have hi' : i < n := Finset.mem_range.mp hi
  have hj : n - 1 - i < xs.length := by omega
  have hval := ht (n - 1 - i) hj
  rw [hx] at hval
  simp only [xs, List.getElem_ofFn, show n - 1 - (n - 1 - i) = i by omega] at hval
  rw [draw_value _ _ hp, hval, Nat.mod_eq_of_lt (ZMod.val_lt _), ZMod.natCast_zmod_val]

end Refinement.StrictEDF.Fair
