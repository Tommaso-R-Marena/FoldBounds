# Axiom-gate regression fixtures

`real_exploit_reports.log` contains five lines of **real** `#print axioms` output from Lean 4.28.0
(Mathlib v4.28.0), captured on 2026-11-13 from a throwaway build that was never committed. That
build added three files:

* `FoldBounds/Sub/Hole.lean` held a `sorry` in a subdirectory, which the non-recursive source
  scan does not see.
* `FoldBounds/Sub/Forged.lean` held `axiom «Classical.choice» : False`, a single name component
  containing a dot.
* Two clean-looking theorems in scanned files used them.

The first report wraps across lines, with `sorryAx` on a continuation line (finding F3e). The
second report lists the forged `«Classical.choice»` (finding F3f). The previous
`check_lean_sources.py` accepted both, printing "standard axioms only". The tests in
`tests/test_check_lean_sources.py` require the hardened script to reject them.

## `real_forged_name_reports.log` (finding R1, 2026-11-27)

These are **real** Lean 4.28.0 reports, stored byte-exact; read the file with `split("\n")`,
never `splitlines()`. They were captured from throwaway files that were never committed:
`Probe.lean` and `Hide.lean` were written by the final adversarial review of the gate change,
and `HygHide.lean` reproduces its ASCII variant.

Each file adds an axiom through a metaprogram, `addDecl (.axiomDecl …)` inside `#eval`, so the
source contains no `axiom` keyword. The axiom's name is one that Lean prints **without escaping**:

| report | forged name | printed as |
|---|---|---|
| `framing1`, `Q.hidden` | component `"propext]\n»"` (contains `»`, cannot be escaped) | `propext]`, line break, ` »` |
| `framing2`, `HygHide.t` | `"propext]\n"._hyg.1` (macro-scoped, escaping off) | `propext]`, line break, ` ._hyg.1`, pure ASCII |
| `framing3` | `"propext]\n".x✝` (inaccessible, escaping off) | `propext]`, line break, ` .x✝` |
| `framing4` | contains U+2028 | one Lean line; Python's `splitlines()` splits it |
| `control` | `"propext]\nfoo"` (escapable) | `«propext]`, line break, ` foo»` |

In `Q.hidden` and `HygHide.t`, the forged name closes the report early. The real remainder of the
list, including `sorryAx` (and in `Q.hidden` `Lean.ofReduceBool` and `Lean.trustCompiler` from
`native_decide`), then sits on a line that the previous parser skipped as unrelated output. The
previous gate printed "standard axioms only" for these proofs of `False`.

`P.Z₁` is the real report for a legitimate theorem named `FoldBounds.P.Z₁`. The gate rejects it
because declaration names must be ASCII.

Two related attacks have no fixture, because no log parser can catch them. They are documented
limits in `scripts/check_lean_sources.py`:
* overriding `#print axioms` through `@[command_elab Lean.Parser.Command.printAxioms]`;
* skipping the kernel through `set_option debug.skipKernelTC true` plus `addDecl`.
