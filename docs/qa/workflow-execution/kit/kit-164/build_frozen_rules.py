"""Build frozen-rules.md from ticket-snapshot.md (KIT-295 7.0 item 1), byte for byte.

Run from any directory with:  python3 -I build_frozen_rules.py
The script reads ticket-snapshot.md beside it, copies each listed line range unchanged,
appends the section "Choices still open at the freeze" (written by the preparer, not verbatim),
writes frozen-rules.md and then re-reads it and checks every block against the snapshot.
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SNAPSHOT = os.path.join(HERE, "ticket-snapshot.md")
OUT = os.path.join(HERE, "frozen-rules.md")

# (title, start_line, end_line), 1-based, inclusive, on ticket-snapshot.md.
RANGES = [
    ("0 Authority: methods ledger rows (VAL-1 to VAL-47 as cited), pool rows, the RUV record", 25, 31),
    ("Standing rules: no product change, no option changed, package under test", 35, 35),
    ("1.1 the options under test: arm ids, tiers, methods, controls, k rules, simulator arms", 43, 50),
    ("1.1 route facts (gate, `none`, no covariate other than W, association check threshold)", 54, 54),
    ("1.2 how the simulations defined and scored association; rules 1 to 7", 58, 60),
    ("1.3 why the design is exact truth: exact null, binomial thinning, library sizes", 64, 73),
    ("1.4 what is a gate here", 77, 77),
    ("2.1 bounded outcome", 83, 91),
    ("2.2 out of scope", 95, 99),
    ("3 feasibility gates G-A to G-D, entry conditions, stop rules, branches, coverage regime", 105, 116),
    ("4 data, provenance, licence handling, generated tables", 122, 126),
    ("5.1 association of a constructed design; placement by protocol", 132, 136),
    ("5.2 primary families E1, E2, N: donors, batches, patterns, batch sets, libraries, size, variants, planting, truth, seeds", 138, 162),
    ("5.3 arms, supplied lists, oracle, calls, refusals, tolerance", 164, 185),
    ("5.4 measures per design and arm", 187, 197),
    ("5.5 aggregation", 199, 201),
    ("5.6 intervals: delete-one-batch jackknife, log scale, degrees of freedom, laboratory unit", 203, 211),
    ("5.7 what the intervals can resolve", 213, 248),
    ("5.8 secondary families R8 and R21", 250, 267),
    ("5.9 hypotheses and testing order: steps 1 to 5, guards, rows 1L and 2L, margins, void level, secondary", 269, 293),
    ("5.10 what the result means for the default: supports, contradicts, inconclusive, precedence", 295, 302),
    ("5.11 why this tunes nothing", 304, 306),
    ("5.12 agreement with the app's recommendations: REC-1 to REC-5, comparability, precision floor, multiplicity", 308, 323),
    ("5.13 multiplicity", 325, 327),
    ("5.14 threats to validity and falsification", 329, 349),
    ("6 reproducibility", 355, 364),
    ("7.1 files", 372, 380),
    ("7.3 to 7.5 kernel path, error classes, memory, time, platform", 388, 402),
    ("8 acceptance criteria", 408, 422),
    ("9 tests (definitions of the scoring quantities and the formation rules)", 428, 435),
    ("10 verification and experiment budget, ceiling, correction pass, stop rules (the section also holds cost arithmetic)", 441, 471),
    ("11 points P1 to P3 as answered", 503, 506),
    ("12 deliverables", 514, 517),
    ("13 risks, mitigations, rollback", 523, 537),
    ("14 decisions that are the user's, answered, and C01, C02", 543, 569),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md` (ticket revision 1.10, status `pending`, lines 6 and 13). Nothing below is
applied to the frozen text above; the later resolution of each item is post-look. Registers and
dates are those the ticket gives. KIT-164's data preparation is KIT-163's `prepare.R` (line 122);
this ticket has no preparation of its own at the freeze, so its step-P pin (7.0 item 3) is KIT-163's.

### A. Owner decisions

| Id | Item | Lines | State |
|---|---|---|---|
| O1 | C02 (pool row X16): the power guard of steps 1, 2, 1L and 2L. The ticket carries the auditor's recommendation (lower bound of the arm's mean power at E1 strong above 0.20, else at best `inconclusive`); the alternative is no guard, and a stronger guard (power against the oracle at strong) is the owner's margin. No lifecycle declaration and no counted request until the owner answers | 105, 281, 558, 563, 819, 842 | open, owner's |
| O2 | The owner's RUV-default ruling on KIT-188's figures (VAL-84 (3), VAL-106 (4)): a non-ticket prerequisite of the release commit this ticket is run at | 821 | pending, owner's |
| O3 | The owner's answer to KIT-159's D19 could add a product ticket before the release commit | 35 | pending, owner's |
| O4 | KIT-220 pending the owner's SD-5 (recommended yes, would make 32 prerequisite tickets) | 821 | pending, owner's |
| O5 | Budget: the two stated f = 2 cases above the 450 core-hour ceiling (469 with the refused-design replays, 506 with G-D at the T-COV rate) and the serial figure (886) return to the owner; a projection above 450 stops the ticket before the counted run | 465, 467, 469, 565, 823 | contingent, owner's |
| O6 | Whether to offer a known-batch term in the package (pool row O8): "its own decision after the paper" | 182 | deferred, out of scope |

C01 (G-D's calibrated critical value) is answered: "wider interval", option (a), VAL-50, 2026-11-23 (lines 558, 817, 829); it is not open.

### B. Proposed texts not applied (section 21.3, register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| P1 | G-D's encoding and section 11 against KIT-159 revision 1.23 (the harness text has since reached revision 1.28): whether G-D's output records `se_inflation` and the one-sided misses as revision 1.23 prints them (VAL-165 (3)), and whether `valJackknife(critical = c)` is accepted with c above t (VAL-165 (1)). No text proposed until the re-check | 838, 820 | auditor | open |
| P2 | VAL-50's indicative size ("c about 2.7, intervals about 28 % wider") against 5.7 and the C01 row, which quote c = 2.52 and about 21 % wider. Proposed rewording of the C01 row and 5.7 arithmetic at 2.7 beside 2.52; no rule depends on either figure, the calibration fixes c | 840, 233, 562 | auditor | proposed, not applied |
| P3 | Proposed real-data sentences for each option's note (M22), only for readings above the precision floor; the user sets wording | 516 | owner | not applied |

Section 21.3 N4 (KIT-210's remedy) is recorded as not applicable to this ticket (line 844); it is not an open choice.

### C. Pending gates and facts the ticket records as not yet met

| Item | Lines | State |
|---|---|---|
| Gates G-A (secondary null class), G-B (batch strength against the simulated factor), G-C (kernel identity, 15 designs drawn by `identity_seed` 164600), G-D (interval coverage and the calibrated critical value c) | 85, 109 to 114 | unanswered; `gates.md` does not exist |
| KIT-159 acceptance criterion A1 (L1a, L1b, L2, L3; G1 to G6, G8, G10 to G15; G5 for every route; the harness suite re-run at a commit holding every product merge); no lifecycle or counted request before it (register CC3) | 410, 820 | open; met only after the last product merge |
| KIT-163 gates F1 to F3 and F6 passed, and F2's branch (eight or five batches; fixes R8's batch complement, its set count and design count, and whether R8 is "not formed") | 107, 262, 410 | pending |
| The measured chunk factor f (KIT-159 G14 (c), L1b) and the per-design time under four concurrent chunks | 441, 467, 820 | unmeasured; the sizing rule uses only the measurement |
| `release_commit`: the plan's "Release-commit prerequisites" table, 31 tickets marked yes on 2026-11-25, 15 not merged (KIT-190, 198, 200, 201, 202, 204, 212, 213, 214, 215, 216, 217, 218, 219, 221) | 35, 821 | pending |
| Non-ticket prerequisites of the release commit: the RUV-default ruling (O2), the RUV design gate off (KIT-210's remedy does not apply here, line 844) | 821 | pending |
| Calibrated critical values c per table and the confirmation branch ("calibrated in sample") | 114, 233, 467 | not computed; set by the rule the lifecycle declaration pins |
| m, the size of the contradiction family, and the Bonferroni level 1 - 0.05/m; the simulated verdicts and file hashes copied into the declaration | 322, 374, 535 | not yet counted or copied; fixed in the lifecycle declaration |
| Step 5's expected power branch and the tau and tau_r estimates with the expected resolution | 248, 283, 471 | recorded in the lifecycle and counted declarations |
| Design tables `designs/{e,r8,r21}.tsv`, `designs-k164.R`, `kernel-arms-k164.R`, `scoring-k164.R`, `tests/` | 126, 358, 372 to 380 | none exists at this commit; the scoring code is written after the stage's look (see `prelook.md` (f)) |
| Chunk sizes and the refused-design replay list (`set.seed(6490000 + family index)`) | 449, 471 | set in the declarations |
| Section 11's mechanisms were written against KIT-159 revisions 1.2 to 1.6 | 477, 820 | re-check is P1 |

### D. Open audit findings

The closure tables (sections 15, 16, 19, 20, 21.2) record the findings of the registers
`AUDIT-KIT-164` (Fable register of the first round), `AUDIT-KIT-164-plan-round2-20261123.md` (C01 to C15,
2026-11-23), `AUDIT-KIT-164-plan-round2-recheck-20261123.md` (R01 to R04, N1 to N3, 2026-11-23) and
`AUDIT-KIT-164-plan-round2-recheck2-20261123.md` (R05, R06, 2026-11-23) as applied (lines 769 to 809, 829
to 834); the ticket's own "Open: none" (line 765) is at revision 1.4 and is superseded. The items still
waiting for an auditor or the owner are P1 and P2 above (lines 838, 840) and O1 (line 842).

### E. Choices the ticket leaves to its later implementation

1. The design tables (batch sets, positions, libraries, planted genes) are produced by `designs-k164.R` from the seeds of 5.2 and 5.8 and committed with the lifecycle declaration (lines 126, 358); none exists at the freeze, so no design table is frozen here.
2. The ticket's constructed designs (pseudo-groups, thinning, planting) are not repeated by KIT-295 (KIT-297 3.2 and RD-03); only the Quartet counts and KIT-163's reference are shared.
'''


def read_lines(path):
    with open(path, "rb") as f:
        return f.read().splitlines(keepends=True)


def main():
    lines = read_lines(SNAPSHOT)
    n = len(lines)
    sha = hashlib.sha256(open(SNAPSHOT, "rb").read()).hexdigest()
    out = []
    head = (
        "# KIT-164 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-164/ticket-snapshot.md`, ticket revision 1.10, "
        "%d lines.\n\nSnapshot SHA-256: `%s`\n\n"
        "Each block below is copied byte for byte from the snapshot by `build_frozen_rules.py` "
        "(run with `python3 -I`), preceded by one line `Snapshot lines A to B: title`. "
        "The last section is written by the preparer and is not verbatim. No rule is edited by what "
        "KIT-295 shows.\n\n" % (n, sha)
    ).encode("utf-8")
    out.append(head)
    total = 0
    prev_end = 0
    for title, a, b in RANGES:
        if not (1 <= a <= b <= n):
            sys.exit("range out of bounds: %s %d %d" % (title, a, b))
        if a <= prev_end:
            sys.exit("ranges overlap or are unordered at %s" % title)
        prev_end = b
        out.append(("Snapshot lines %d to %d: %s\n\n" % (a, b, title)).encode("utf-8"))
        block = b"".join(lines[a - 1:b])
        if not block.endswith(b"\n"):
            block += b"\n"
        out.append(block)
        out.append(b"\n")
        total += b - a + 1
    out.append(OPEN_CHOICES.encode("utf-8"))
    with open(OUT, "wb") as f:
        f.write(b"".join(out))

    # Check: every block of the output equals the snapshot lines.
    data = open(OUT, "rb").read()
    pos = 0
    for title, a, b in RANGES:
        marker = ("Snapshot lines %d to %d: %s\n\n" % (a, b, title)).encode("utf-8")
        i = data.index(marker, pos)
        block = b"".join(lines[a - 1:b])
        if not block.endswith(b"\n"):
            block += b"\n"
        start = i + len(marker)
        if data[start:start + len(block)] != block:
            sys.exit("MISMATCH in block %d to %d" % (a, b))
        pos = start + len(block)
    snap_bytes = sum(len(x) for x in lines)
    copied = sum(len(b"".join(lines[a - 1:b])) for _, a, b in RANGES)
    print("blocks: %d, verbatim lines: %d of %d (%.1f percent), bytes: %d of %d (%.1f percent)" % (
        len(RANGES), total, n, 100.0 * total / n, copied, snap_bytes, 100.0 * copied / snap_bytes))
    print("all blocks equal the snapshot lines; snapshot sha256 %s" % sha)


if __name__ == "__main__":
    main()
