#!/usr/bin/env python3
"""Fail-closed Lean source hygiene and declaration-driven axiom-output audit.

Usage:
    python3 scripts/check_lean_sources.py            # source audit only
    python3 scripts/check_lean_sources.py AXIOM_LOG  # source audit + axiom-output audit

AXIOM_LOG is the output of `lake env lean FoldBounds/AxiomAudit.lean`.

Hardening (findings F3e and F3f of the 2026-11 assurance audit):

* F3e. Lean wraps long `#print axioms` reports over several lines. The previous parser read
  only the first line of each report, so an axiom printed on a continuation line was never
  examined. Reports are now parsed across lines up to the closing bracket. The following all
  FAIL: a report whose bracket never closes (truncated output), trailing text after the
  bracket, an unconsumed report-like line, and a report in an unrecognised format.
* F3f. A user axiom declared as `axiom «Classical.choice» : False` is a single name component
  that contains a dot, and Lean prints it as `«Classical.choice»`. The previous parser
  extracted identifier-like substrings and read that as the trusted `Classical.choice`. The
  previous source regex `\\baxiom\\s+\\w+` also did not match `axiom «`. Now every axiom
  entry, after splitting on commas, must EXACTLY equal one of the authorised names. Anything
  else FAILS: guillemets, private names such as `_private.M.0.propext`, primed or
  macro-scoped variants, other namespaces. The source scan also matches `axiom` followed by
  `«`.

* R1 (final adversarial review of this change, 2026-11-27). Lean's name printer does NOT
  always escape non-standard names. It prints a component containing `»` raw, and it turns
  escaping off for macro-scoped names (`..._hyg.N`), inaccessible names (`x✝`) and roots
  starting with `#` or `?`. A metaprogram can add an axiom (`addDecl`, no `axiom` keyword)
  whose printed name contains `]` and a line break. Lean then closes the report early, and the
  real remainder of the list (for example `sorryAx`) lands on a line that the previous parser
  skipped. One real variant is pure ASCII:
      'FoldBounds.X' depends on axioms: [propext]
       ._hyg.1, sorryAx]
  Now every line of the log must be a report header or a continuation of the report that is
  currently open, so nothing is skipped. The log may contain only printable ASCII and `\\n`.
  Lines are split on `\\n` only, because Python's `splitlines()` also splits on U+2028 and
  U+0085, which Lean does not. Whatever text a forged name injects, the real remainder of the
  list is then either parsed as entries, so an unauthorised axiom is reported, or rejected.

Accepted declaration names are `FoldBounds.` followed by ASCII letters, digits and `_ . ' ! ?`.
A non-ASCII declaration name, such as one with a subscript, is rejected. The gate fails closed
and such a declaration cannot be audited by this script.

Known coverage limits. These are documented and deliberately NOT changed here; each needs its
own separately reviewed strengthening:
  1. The source scan covers only `FoldBounds/*.lean` (non-recursive), not subdirectories or
     `scripts/*.lean`.
  2. `native_decide` is not forbidden in source. It is caught only when a declaration that
     uses it is listed in AxiomAudit.lean, via `Lean.ofReduceBool`.
  3. Only declarations listed in `FoldBounds/AxiomAudit.lean` are audited. The floor of 34
     entries predates the current 50.
  4. The gate checks Lean's *printed* output, not `Name` values. The defence against forged
     names is the argument in R1 about what the printer can emit. That argument is reviewed,
     not proved. A Lean-side `collectAxioms` check with `Name` equality would remove the
     dependency.
  5. The printed output can itself be forged. An imported module can override `#print axioms`
     (`@[command_elab Lean.Parser.Command.printAxioms]`) and print a clean report for any
     declaration. No log parser can detect this; it needs an out-of-band auditor.
  6. The kernel check can be skipped. `set_option debug.skipKernelTC true` with `addDecl`
     produces an unchecked theorem, possibly of `False`, that reports no axioms. Detecting it
     needs a kernel replay of the environment (lean4checker-style).
  7. The source scan is lexical. It does not see `axiom` separated from its name by a comment,
     a direct `sorryAx` term, `implemented_by` inside an attribute list or added with
     `attribute [...]`, or declarations created by metaprograms.
"""
from pathlib import Path
import re
import sys

AUTHORISED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

# `axiom` followed, after optional whitespace, by an identifier start or a guillemet. The
# lookahead keeps the plural "axioms" in prose from matching. Every string matched by the
# previous pattern `\baxiom\s+\w+` is still matched.
FORBIDDEN_SOURCE = re.compile(
    r"\b(?:sorry|admit)\b|\baxiom(?=[\s«])\s*[\w«]|@\[\s*implemented_by\b"
)

# ASCII-only declaration names; primes, `!` and `?` are legal in Lean identifiers.
DECLARATION_NAME = r"FoldBounds\.[A-Za-z0-9_.'!?]+"

# Used with fullmatch. A name cannot contain a space, so the split into name and kind is unique.
REPORT_HEADER = re.compile(
    rf"'(?P<name>{DECLARATION_NAME})' "
    r"(?P<kind>does not depend on any axioms|depends on axioms: \[)(?P<rest>.*)"
)

PRINTABLE_ASCII = frozenset(chr(code) for code in range(0x20, 0x7F))


def fail(message: str) -> None:
    raise SystemExit(message)


def check_log_alphabet(log: str) -> None:
    """R1: the log may contain only printable ASCII characters and `\\n` line breaks."""
    for number, line in enumerate(log.split("\n"), start=1):
        bad = sorted({char for char in line if char not in PRINTABLE_ASCII})
        if bad:
            codes = [f"U+{ord(char):04X}" for char in bad]
            fail(f"Non-ASCII or control character {codes} in axiom log, line {number}: {line!r}")


def parse_axiom_reports(log: str) -> dict[str, frozenset[str]]:
    """Parse LOG, which must consist ONLY of `#print axioms` reports. Fail closed otherwise.

    Every line must be a report header or a continuation of the report that is currently open
    (R1). Nothing is skipped. Each report is parsed up to its closing bracket (F3e), and every
    entry must exactly equal an authorised axiom name (F3f).
    """
    lines = log.split("\n")  # never splitlines(): it also splits on U+2028/U+0085 (R1)
    if lines and lines[-1] == "":
        lines.pop()  # the final newline
    reports: dict[str, frozenset[str]] = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        match = REPORT_HEADER.fullmatch(line)
        if match is None:
            if "depends on axioms" in line or "does not depend on any axioms" in line:
                fail(f"Unparseable axiom report (line {i + 1}): {line!r}")
            fail(f"Unexpected line {i + 1} outside any axiom report: {line!r}")
        name, kind, rest = match.group("name"), match.group("kind"), match.group("rest")
        if name in reports:
            fail(f"Duplicate axiom output: {name}")
        if kind == "does not depend on any axioms":
            if rest:
                fail(f"Trailing text after axiom report for {name}: {rest!r}")
            reports[name] = frozenset()
            i += 1
            continue
        body = rest
        # F3e: collect continuation lines until the closing bracket. A continuation line starts
        # with a space; any other line, or the end of the log before ']', means truncation.
        while "]" not in body:
            i += 1
            if i >= len(lines):
                fail(f"Truncated axiom report for {name}: no closing ']'")
            continuation = lines[i]
            if not continuation.startswith(" "):
                fail(f"Truncated axiom report for {name}: line {i + 1} is not a continuation")
            body += "\n" + continuation
        inside, _, after = body.partition("]")
        if after:
            fail(f"Trailing text after axiom report for {name}: {after!r}")
        if "[" in inside:
            fail(f"Nested '[' in axiom report for {name}")
        entries = [entry.strip(" \n") for entry in inside.split(",")]
        if any(entry == "" for entry in entries):
            fail(f"Empty axiom entry in report for {name}: {inside!r}")
        # F3f: exact comparison with the authorised names, never substring extraction.
        unexpected = sorted(set(entries) - AUTHORISED_AXIOMS)
        if unexpected:
            fail(f"Unexpected axioms for {name}: {unexpected}")
        reports[name] = frozenset(entries)
        i += 1
    return reports


def main() -> None:
    source_files = sorted(Path("FoldBounds").glob("*.lean"))
    if len(source_files) < 10:
        fail(f"Missing expected Lean modules: found only {len(source_files)}")
    for path in source_files:
        if FORBIDDEN_SOURCE.search(path.read_text(encoding="utf-8")):
            fail(f"Forbidden proof hole, custom axiom, or implementation override: {path}")
    print(f"Source audit: {len(source_files)} Lean modules, no forbidden proof bypasses")

    audits = re.findall(
        rf"^#print axioms ({DECLARATION_NAME})\s*$",
        Path("FoldBounds/AxiomAudit.lean").read_text(encoding="utf-8"),
        re.MULTILINE,
    )
    if len(audits) < 34 or len(audits) != len(set(audits)):
        fail("Audit must preserve 34 original declarations and have no duplicates")
    if "FoldBounds.Executable.check_sound" not in audits:
        fail("Executable.check_sound must be included in the axiom audit")

    if len(sys.argv) > 1:
        # Read bytes: text mode would translate a stray '\r' into a line break before the
        # alphabet check could see it.
        try:
            log = Path(sys.argv[1]).read_bytes().decode("utf-8")
        except UnicodeDecodeError as error:
            fail(f"Axiom log is not valid UTF-8: {error}")
        check_log_alphabet(log)
        reports = parse_axiom_reports(log)
        if set(reports) != set(audits):
            missing = sorted(set(audits) - set(reports))
            extras = sorted(set(reports) - set(audits))
            fail(f"Axiom-audit mismatch. Missing: {missing}; extras: {extras}")
        print(f"Axiom audit: {len(audits)} declarations, standard axioms only")


if __name__ == "__main__":
    main()
