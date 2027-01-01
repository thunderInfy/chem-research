import H2Depth
import GapRoute
import Lean.Util.CollectAxioms

/-! Run after `lake build`: `lake env lean CheckAxioms.lean`. It is an error, with a nonzero exit code, if

* a constant from one of our own files rests on an axiom other than `propext`, `Classical.choice` and `Quot.sound`.
  `sorry` is the axiom `sorryAx`, and `native_decide` adds one too;
* a file in `H2Depth/` or `GapRoute/` is not imported by `H2Depth.lean` or `GapRoute.lean`, as nothing would then build or check
  it;
* one of the two folders has no theorem.

It looks at everything our files declare, so a theorem need not be in a list to be checked. It does not see `example`s, which leave
nothing behind; `lake build --wfail` stops at a `sorry` there. It trusts the files that Lean has compiled. -/

open Lean Elab Command

def allowed : List Name := [``propext, ``Classical.choice, ``Quot.sound]

run_cmd do
  let env ← getEnv
  -- `moduleNames` is computed at every use, so it is read once
  let modules := env.header.moduleNames
  for root in ["H2Depth", "GapRoute"] do
    let ours := modules.map (·.getRoot == .mkSimple root)
    for file in ← System.FilePath.walkDir root do
      if file.extension == some "lean" then
        let module := (file.withExtension "").components.foldl (fun (n : Name) s => n.str s) .anonymous
        unless modules.contains module do
          logError m!"{file} is not imported by {root}.lean"
    let mut theorems := 0
    for (name, info) in env.constants.map₁.toList do
      let some index := env.getModuleIdxFor? name | continue
      unless ours[index.toNat]! do continue
      if info matches .thmInfo _ then theorems := theorems + 1
      let bad := (← collectAxioms name).toList.filter (!allowed.contains ·)
      unless bad.isEmpty do logError m!"{name} rests on {bad}"
    if theorems == 0 then logError m!"no theorem found in {root}"
    logInfo m!"{theorems} theorems in {root} looked at"
