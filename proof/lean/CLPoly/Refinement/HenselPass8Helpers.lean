import CLPoly.Generated.Pass8HenselPipeline
import Mathlib.Tactic.Positivity

set_option autoImplicit false

namespace Refinement.HenselPass8Helpers

open Generated.StrictHensel
open Generated.Pass8HenselPipeline

/-- The machine guard, lookup and back edge use exactly the natural
indices on the source's representable interval. -/
theorem productWordBody_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp)
    (again : Int32 → SparsePolyZp → RawExec SparsePolyZp)
    (stop index : Nat) (product : SparsePolyZp)
    (hstop : stop < 2 ^ 31) (hindex : index < 2 ^ 31) :
    leftProductWordBody ops factors again (Int32.ofNat stop) (Int32.ofNat index) product =
      (if index < stop then
        match factors[index]? with
        | none => .error (.outOfBounds factors.size index)
        | some factor => do
            let next ← ops.mul product factor
            again (Int32.ofNat (index + 1)) next
      else .ok product) := by
  have hnonneg : 0 ≤ (Int32.ofNat index).toInt64 := by
    rw [Int64.le_iff_toInt_le, Int32.toInt_toInt64, Int32.toInt_ofNat_of_lt hindex]
    exact Int.natCast_nonneg _
  have hoffset : (Int32.ofNat index).toInt64.toUInt64.toNat = index := by
    rw [Int64.toNat_toUInt64_of_le hnonneg, Int32.toNatClampNeg_toInt64,
      Int32.toNatClampNeg_ofNat_of_lt hindex]
  simp only [leftProductWordBody, Int32.ofNat_lt_iff_lt hindex hstop, hoffset, Int32.ofNat_add]
  rfl

theorem rightProductWordBody_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp)
    (again : Int32 → SparsePolyZp → RawExec SparsePolyZp)
    (stop index : Int32) (product : SparsePolyZp) :
    rightProductWordBody ops factors again stop index product =
      leftProductWordBody ops factors again stop index product := rfl

theorem leftProductLoop_unfolds_word (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat) (product : SparsePolyZp)
    (hstop : stop < 2 ^ 31) (hindex : index < 2 ^ 31) :
    leftProductLoop ops factors stop index product =
      leftProductWordBody ops factors
        (fun i => leftProductLoop ops factors stop i.toNatClampNeg)
        (Int32.ofNat stop) (Int32.ofNat index) product := by
  rw [productWordBody_eq _ _ _ _ _ _ hstop hindex, leftProductLoop]
  split
  next h =>
    have hnext : index + 1 < 2 ^ 31 := by omega
    simp only [Int32.toNatClampNeg_ofNat_of_lt hnext]
    cases factors[index]? <;> rfl
  next => rfl

theorem rightProductLoop_unfolds_word (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat) (product : SparsePolyZp)
    (hstop : stop < 2 ^ 31) (hindex : index < 2 ^ 31) :
    rightProductLoop ops factors stop index product =
      rightProductWordBody ops factors
        (fun i => rightProductLoop ops factors stop i.toNatClampNeg)
        (Int32.ofNat stop) (Int32.ofNat index) product := by
  rw [rightProductWordBody_eq, productWordBody_eq _ _ _ _ _ _ hstop hindex, rightProductLoop]
  split
  next h =>
    have hnext : index + 1 < 2 ^ 31 := by omega
    simp only [Int32.toNatClampNeg_ofNat_of_lt hnext]
    cases factors[index]? <;> rfl
  next => rfl

theorem leftProductLoop_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat) (product : SparsePolyZp) :
    leftProductLoop ops factors stop index product =
      henselTreeProductLoopRawIR ops factors stop index product := by
  rw [leftProductLoop, henselTreeProductLoopRawIR]
  split
  next h =>
    cases hfactor : factors[index]? with
    | none => rfl
    | some factor =>
      cases hmul : ops.mul product factor with
      | error fault => simp [hmul, bind, Except.bind]
      | ok next =>
        simpa [hmul, bind, Except.bind] using
          leftProductLoop_eq ops factors stop (index + 1) next
  next h => rfl
termination_by stop - index
decreasing_by omega

theorem rightProductLoop_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat) (product : SparsePolyZp) :
    rightProductLoop ops factors stop index product =
      henselTreeProductLoopRawIR ops factors stop index product := by
  rw [rightProductLoop, henselTreeProductLoopRawIR]
  split
  next h =>
    cases hfactor : factors[index]? with
    | none => rfl
    | some factor =>
      cases hmul : ops.mul product factor with
      | error fault => simp [hmul, bind, Except.bind]
      | ok next =>
        simpa [hmul, bind, Except.bind] using
          rightProductLoop_eq ops factors stop (index + 1) next
  next h => rfl
termination_by stop - index
decreasing_by omega

theorem leftProductRange_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (start stop : Nat) :
    productRange leftProductLoop ops factors start stop =
      henselTreeProductRangeRawIR ops factors start stop := by
  unfold productRange henselTreeProductRangeRawIR
  split
  next h =>
    cases factors[start]? <;> simp [leftProductLoop_eq]
  next h => rfl

theorem rightProductRange_eq (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (start stop : Nat) :
    productRange rightProductLoop ops factors start stop =
      henselTreeProductRangeRawIR ops factors start stop := by
  unfold productRange henselTreeProductRangeRawIR
  split
  next h =>
    cases factors[start]? <;> simp [rightProductLoop_eq]
  next h => rfl

private theorem binomialLoop_eq (n k i : Int64) (result : ZZ)
    (hi : 0 ≤ i.toInt) (hk : k.toInt ≤ n.toInt) (hn : 0 ≤ n.toInt) :
    (_loop___binomial_0_ir i result k n).2 =
      __binomial_loop_raw_ir n.toNatClampNeg k.toNatClampNeg i.toNatClampNeg result := by
  rw [_loop___binomial_0_ir, __binomial_loop_raw_ir]
  by_cases hmore : i < k
  · have hlt := Int64.lt_iff_toInt_lt.mp hmore
    have hmax := k.toInt_lt
    have hnmax := n.toInt_lt
    have hiCast : (i.toNatClampNeg : Int) = i.toInt := Int.toNat_of_nonneg hi
    have hnCast : (n.toNatClampNeg : Int) = n.toInt := Int.toNat_of_nonneg hn
    have hnext : (i + 1).toInt = i.toInt + 1 := by
      rw [Int64.toInt_add]
      change (i.toInt + 1).bmod (2 ^ 64) = _
      apply Int.bmod_eq_of_le <;> omega
    have hsub : (n - i).toInt = n.toInt - i.toInt := by
      rw [Int64.toInt_sub]
      apply Int.bmod_eq_of_le <;> omega
    have hstep : (i + 1).toNatClampNeg = i.toNatClampNeg + 1 := by
      change (i + 1).toInt.toNat = i.toInt.toNat + 1
      omega
    have hnat : i.toNatClampNeg < k.toNatClampNeg := by
      change i.toInt.toNat < k.toInt.toNat
      omega
    simp only [hmore, hnat, dif_pos, if_pos, hiCast, hnCast, hsub, hnext]
    rw [binomialLoop_eq n k (i + 1) _ (by omega) hk hn, hstep]
  · have hnat : ¬ i.toNatClampNeg < k.toNatClampNeg := by
      rw [Int64.lt_iff_toInt_lt] at hmore
      change ¬ i.toInt.toNat < k.toInt.toNat
      omega
    simp [hmore, hnat]
termination_by (k.toInt - i.toInt).toNat
decreasing_by omega

theorem binomial_eq (n k : Int64) : __binomial_ir n k = __binomial_raw_ir n k := by
  unfold __binomial_ir __binomial_raw_ir
  by_cases hbad : k < 0 ∨ k > n
  · simp [hbad, Bool.or_eq_true]
  · have hk := not_or.mp hbad
    have hkpos : 0 ≤ k.toInt := by
      rw [Int64.lt_iff_toInt_lt, Int64.toInt_zero] at hk
      omega
    have hkn : k.toInt ≤ n.toInt := by
      have h := hk.2
      change ¬ n < k at h
      rw [Int64.lt_iff_toInt_lt] at h
      omega
    have hnpos : 0 ≤ n.toInt := by omega
    have hsub : (n - k).toInt = n.toInt - k.toInt := by
      have hmax := n.toInt_lt
      rw [Int64.toInt_sub]
      apply Int.bmod_eq_of_le <;> omega
    simp only [Bool.or_eq_true, decide_eq_true_eq, hbad, if_false, beq_iff_eq]
    split
    · rfl
    · split
      · exact binomialLoop_eq n (n - k) 0 1 (by decide) (by omega) hnpos
      · exact binomialLoop_eq n k 0 1 (by decide) hkn hnpos

private theorem normLoop_eq (f : SparsePolyZZ) (i : Nat) (sum : ZZ) :
    (_loop___upoly_norm_l2_sq_upoly_0_ir i sum f).2 =
      (f.toList.drop i).foldl (fun s term => s + term.2 * term.2) sum := by
  rw [_loop___upoly_norm_l2_sq_upoly_0_ir]
  split
  next h =>
    rw [getElem!_pos f i h, normLoop_eq]
    have hlist : i < f.toList.length := by simpa using h
    rw [← List.getElem_cons_drop hlist]
    simp
  next h =>
    rw [List.drop_of_length_le (by simpa using Nat.le_of_not_gt h)]
    rfl
termination_by f.size - i
decreasing_by omega

theorem norm_eq (f : SparsePolyZZ) :
    __upoly_norm_l2_sq_upoly_ir f = __upoly_norm_l2_sq_upoly_raw_ir f := by
  unfold __upoly_norm_l2_sq_upoly_ir __upoly_norm_l2_sq_upoly_raw_ir
  rw [← Array.foldl_toList]
  exact normLoop_eq f 0 0

private theorem newton_eq (n x : Nat) :
    sourceNewton (n : Int) (by positivity) x = (__isqrt_ceil_loop_raw_ir n x : Int) := by
  rw [sourceNewton, __isqrt_ceil_loop_raw_ir]
  by_cases hz : x = 0
  · subst x
    simp
  · let next := (x + n / x) / 2
    have hnext : ((x : Int) + (n : Int) / (x : Int)) / 2 = (next : Int) := by
      push_cast [next]
      rfl
    change (if _ : ((x : Int) + (n : Int) / (x : Int)) / 2 ≥ (x : Int)
      then (x : Int) else sourceNewton (n : Int) _ _) = _
    simp only [hnext, hz, Nat.cast_le]
    by_cases h : next < x
    · have hnot : ¬ x ≤ next := by omega
      simp only [hnot, h, next, ↓reduceDIte]
      exact newton_eq n next
    · have hyes : x ≤ next := by omega
      simp only [hyes, h, next, ↓reduceDIte]
termination_by x
decreasing_by exact h

/-- The emitted Nat bit-count local is the view of the source `size_t`
calculation when its addition is representable. -/
theorem sqrtEstimate_word_eq (n : ZZ)
    (hfits : ZZ.sizeinbase_nat n 2 + 1 < UInt64.size) :
    ((ZZ.sizeinbase n 2 + 1) / 2).toNat =
      (ZZ.sizeinbase_nat n 2 + 1) / 2 := by
  have hbits : ZZ.sizeinbase_nat n 2 < UInt64.size := by omega
  rw [UInt64.toNat_div, UInt64.toNat_add]
  unfold ZZ.sizeinbase
  change (((ZZ.sizeinbase_nat n 2).toUInt64.toNat + 1) % UInt64.size) / 2 = _
  rw [UInt64.toNat_ofNat_of_lt' hbits, Nat.mod_eq_of_lt hfits]

theorem sqrt_eq (n : ZZ) : __isqrt_ceil_ir n = __isqrt_ceil_raw_ir n := by
  unfold __isqrt_ceil_ir __isqrt_ceil_raw_ir
  by_cases hzero : n ≤ 0
  · simp [hzero]
  · have hn : 0 ≤ n := Int.le_of_lt (Int.lt_of_not_ge hzero)
    obtain ⟨m, rfl⟩ := Int.eq_ofNat_of_zero_le hn
    simp only [hzero, ↓reduceDIte, Int.natAbs_natCast]
    change (if _ then _ else _) = _
    simp only [Int.shiftLeft_eq', Int32.toInt_one, one_mul, Int.toNat_natCast, newton_eq]

theorem bound_eq (f : SparsePolyZZ) (leading : UMonomial × ZZ)
    (hhead : f[0]? = some leading) :
    __mignotte_bound_upoly_raw_ir f = .ok (__mignotte_bound_upoly_ir f) := by
  have hi : 0 < f.size := by
    by_contra h
    have he : f = #[] := Array.eq_empty_of_size_eq_zero (by omega)
    simp [he] at hhead
  have hg : f[0] = leading := by simpa [getElem?_pos f 0 hi] using hhead
  have hdegree : get_deg f = Int64.ofInt leading.1.deg := by
    have hnonempty : f.isEmpty = false := by
      rw [Array.isEmpty_eq_false_iff]
      rintro rfl
      simp at hi
    simp [get_deg, hnonempty, getElem!_pos f 0 hi, hg, Int64.ofInt_eq_ofNat]
  simp [__mignotte_bound_upoly_raw_ir, __mignotte_bound_upoly_ir, hhead, hdegree,
    binomial_eq, norm_eq, sqrt_eq]

end Refinement.HenselPass8Helpers
