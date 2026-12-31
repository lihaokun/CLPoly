import CLPoly.Refinement.EDF

namespace B2B.EDFRuntime

def ops {State : Type} (engine : Generated.StrictEDF.RandomEngine State) :
    Generated.StrictEDF.EDFRawOps State :=
  { random := Generated.StrictEDF.__upoly_random_raw_ir engine
    powmod := Refinement.StrictDDF.strictPowmodIR
    gcd := Refinement.StrictDDF.strictDDFGCDIR
    exactDiv := Refinement.StrictDDF.strictExactDivIR
    makeMonic := Refinement.StrictDDF.strictMakeMonicIR
    EntryInvariant := fun _ _ => True }

-- A fault cannot supply the successful trace required by EDFTermination.
-- Abort the B2B driver so the runner reports the failing vector immediately.
private unsafe def abortRetry {α : Type} (fault : RawFault) : α :=
  match unsafeIO (do
    try IO.eprintln s!"EDF retry fault: {repr fault}" catch _ => pure ()
    IO.Process.exit 1 : IO α) with
  | .ok result => result
  | .error err => abortRetry (dbgTrace s!"failed to exit: {err}" fun _ => fault)

/-- Run the literal EDF retry body until it produces a proper factor, and
record that concrete run as the finite trace consumed by the generated
well-founded EDF.  There is no retry counter and no candidate oracle. -/
unsafe def buildRetryTrace {State : Type}
    (ops : Generated.StrictEDF.EDFRawOps State)
    (f : SparsePolyZp) (d : UInt64) (rng : State) :
    Generated.StrictEDF.RetryTrace ops f d rng :=
  let hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size := unsafeCast Unit.unit
  match Generated.StrictEDF.retryAttempt ops f d rng hbudget with
  | .error fault => abortRetry fault
  | .ok (.empty r rngNext) =>
    .empty rng r rngNext (unsafeCast Unit.unit) (unsafeCast Unit.unit)
      (buildRetryTrace ops f d rngNext)
  | .ok (.failed r candidate rngNext) =>
    .failed rng r rngNext candidate hbudget (unsafeCast Unit.unit) (unsafeCast Unit.unit)
      (unsafeCast Unit.unit) (unsafeCast Unit.unit) (buildRetryTrace ops f d rngNext)
  | .ok (.success r candidate rngNext) =>
    .success rng r rngNext candidate hbudget (unsafeCast Unit.unit) (unsafeCast Unit.unit)
      (unsafeCast Unit.unit) (unsafeCast Unit.unit) (unsafeCast Unit.unit)

end B2B.EDFRuntime
