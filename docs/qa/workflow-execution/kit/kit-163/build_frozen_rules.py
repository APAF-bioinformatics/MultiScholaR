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
    ("0 authority: methods ledger rows (VAL-1 to VAL-47), pool rows, the RUV record", 23, 38),
    ("Standing rules: runners, release commit, no product change", 44, 44),
    ("1.2 the bound reference version (v0.2.4)", 85, 85),
    ("1.2 what the three Schurch scripts compute, and the call threshold", 117, 118),
    ("1.3 the replicate problem: mapping declared per data set", 121, 127),
    ("2 bounded outcome and out of scope", 131, 148),
    ("3 feasibility gates F1 to F6 with their stop rules", 152, 163),
    ("4.1 inputs, columns accession and members, the v0.2.3 files", 169, 202),
    ("4.2 licences and the handling of non-redistributable data", 204, 211),
    ("4.3 preparation, buildTruth, featureKey; 4.4 where files live", 213, 234),
    ("5.1 to 5.14 estimands, truth, arms, metrics, anchors, primary endpoints, intervals, secondaries, run design, claims, threats, falsification, descriptive PCA", 240, 505),
    ("6 reproducibility", 509, 522),
    ("7 engineering design: files pinned, reuse, selecting the arms, error classes, platform", 528, 559),
    ("8 acceptance criteria", 563, 580),
    ("9 tests (definitions of the scoring quantities)", 584, 588),
    ("10 core-hour definition, correction and stop rules", 594, 594),
    ("10 correction and stop rules", 636, 638),
    ("11 points P1 to P3 answered", 683, 685),
    ("12.2 ledger rows to be written", 699, 703),
    ("14 decisions: answered", 733, 748),
    ("14 for the owner's information: expected outcomes accepted in advance", 761, 763),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md` (ticket revision 1.10, 2026-11-25). Nothing below is applied to the frozen text
above; the later resolution of each item is post-look. Registers and dates are those the ticket gives.

### A. Proposed texts not applied (section 20.3, register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| N1 | No widening over independent units (VAL-137 (3), VAL-165 (1)): proposed replacements for 5.8's widening bullet, 5.2's resolution line, 5.8's resolution tables, decision 8 (a), decision 9 and section 11 row 15; whether per-unit within-run intervals are printed as well is left to the auditor. The frozen 5.8 above (mandatory widening below 6 units, a declarable default at 6 or more) is the text it contradicts (line 381) | 1034 to 1040; 381 | auditor | proposed, not applied |
| N2 | The yeast primary and its secondaries go through a `flagged` regime at 100 draws (C2 at n = 100 is `flagged` from 95 % to 99.58 %): choices (a) yeast descriptive as 5.8's rule reads now, (b) an owner's ledger row allowing `accept_flagged` for the 100 draws, (c) a ticket coverage regime; nothing is chosen | 1042 | auditor, then owner | open |
| N3 | Q2's jackknife at eight batches with the identity transform is not offered at 95 % to 99.17 % (and `pairs21` at 95 %); whether Q-RC is declared on the log scale is the auditor's | 1044 | auditor | open |
| N4 | Section 11 and 17.5 against KIT-159 revision 1.23 (offered regimes, `coverage_regimes`, `accept_flagged`): checked against revision 1.7 only | 1046 | auditor | open |

### B. Owner decisions open

| Item | Lines | State |
|---|---|---|
| Decision 8: the Quartet comparisons at four units (reading (a) VAL-39 extends to four, or (b) descriptive at four); the scoring rule of 5.8 reads (b) meanwhile | 754, 1020 | open; the lifecycle declaration waits for it |
| Decision 9: margins of Q-cov (0.02), S-titr (0.02) and the S-null RUV member (0.025), the auditor's proposals; until answered the comparisons are declared descriptive | 755, 439, 1020 | open |
| Held item C04 (register `AUDIT-KIT-163-plan-round2-20261123.md`, 2026-11-23): the slope guards' form, two-sided with `require: "match"` or KIT-159 4.6's one-sided form | 757, 365, 996 | open; the lifecycle declaration waits for it |
| F2: Supplementary Table 3 (`41587_2023_1867_MOESM3_ESM.xlsx`, 11,634,318 bytes) is not read; if it does not name the batches used the question returns to the owner (VAL-42) before the lifecycle declaration | 95, 159, 741 | open desk step; fixes the Quartet primary set (eight or five) |

### C. Pending gates and facts the ticket records as not yet met (section 20.1, 2026-11-25)

| Item | Lines | State |
|---|---|---|
| Gates F1 (Quartet counts shape), F3 (truth reproduction under six variants; anchor check of `published`), F4 (the `seqc` tarball read without installing), F5 (Schurch signs), F6 (kernel identity) | 156 to 163 | not run; run in the lifecycle request after KIT-159's gates |
| KIT-159 acceptance criterion A1 (L1a, L1b, L2, L3; G1 to G6, G8, G10 to G15; G5 for every route; the harness suite re-run after the last product merge); no lifecycle or counted request before it (register CC3) | 567, 1014 | open; met only after the last product merge |
| The chunk factor f (G14 (c)) that section 10 uses | 617 to 632, 1014 | unmeasured; the budget (expected 95, ceiling 160 at f = 4) exceeds the 145 the owner accepted and is shown to the owner before the counted declaration |
| Release-commit prerequisites: 31 tickets marked yes on 2026-11-25, 15 not merged (KIT-190, 198, 200, 201, 202, 204, 212 to 219, 221); KIT-220 pending the owner's SD-5 | 1015 | pending |
| The owner's RUV-default ruling on KIT-188's figures (VAL-84 (3), VAL-106 (4)); KIT-210's remedy or the release's warning (VAL-152 (7)) | 1015 | pending, owner's |
| KIT-212, KIT-213 (and KIT-220 if SD-5 is yes) touch this route and are not merged; none changes a scored table at default settings by its own claim | 1016 | pending |
| ERCC rows in the Quartet and Schurch count files, and the ExFold annotation table and its licence for SEQC's ratio-1 subgroup (gate F-S; KIT-297 3.3, 3.4; KIT-295 16, not in this snapshot) | not in the snapshot | not known; counted at preparation (`prepare-counts.tsv`) |

### D. Open audit findings

The second-round register `AUDIT-KIT-163-plan-round2-20261123.md` (C01 to C12, 2026-11-23) is closed at revision 1.9 except C04 (partly applied, rest held: B above) and C07 (applied with a different request split, not as the register wrote it; line 999). The closure register `AUDIT-KIT-163-plan-closure-20261124.md` (2026-11-24) rows A05, A17, SCI-13 and ENG-10 are recorded as partly closed with repairs (lines 863 to 866). The items still waiting for an auditor are N1 to N4 (A) and C04. The plan-stage result audit of the preparation and scoring code is KIT-163's own (ticket 12, 8); no audit of this preparation exists.

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. The stage's units are KIT-297's (3.2 to 3.4), not this ticket's 5.10 units: `quartet_batch` (21 batches alone, D5 against D6), `quartet_bal` (126 libraries), `quartet_pairs` (one pair per class by name, the first in lexicographic order, three donors against D6: 12 units), the six SEQC sites, `schurch_full` and ten `schurch_n6` draws. The snapshot's Q2 uses all 210 pairs and its Y draws 100 per n (lines 452, 455).
2. Which batch of a pair supplies D6: the lexicographically first name (the ticket says "D6 from batch A, the other donor from batch B", line 96).
3. The Quartet `reference_batch` label of a library is the v0.2.4 `Quality == "High quality"` label (line 86); F2 has not read Supplementary Table 3 (B above), so it is not the supplement's list.
4. The coding of the v0.2.4 reference table: `compare` read by the donor token (D5, F7, M8) it holds; `DEGtype` read as up, down, non-DEG or conflicting by its first letters; a table per contrast, class `changed` (R+, with direction) or `reference_negative` (Rr, not nulls, line 254), conflicting genes and genes without a reference value `excluded`.
5. The SEQC site tables' column names, the ERCC flag's coding, the TaqMan and PrimePCR column names and the detection call's coding are not stated (lines 104, 107, 223, 266); `prepare.R` states its assumptions and refuses (`k163_input_unparseable`) when they fail. A row without an Entrez id takes its symbol as `GeneID`. The TaqMan scale (expression or cycle number) is F4's (line 161); the default is expression.
6. The qPCR classes (centred, above 1, below 0.2, line 268) are applied to PrimePCR as to TaqMan; shared Entrez ids are excluded among the kept assays (line 266 says "of the count table").
7. The Schurch count files are read as `*.gbgout` members named `WT_rep<NN>_...` and `Snf2_rep<NN>_...` (the naming is KIT-125's script's, not this ticket's); summary rows are those beginning `__` and the five named rows `no_feature`, `ambiguous`, `too_low_aQual`, `not_aligned`, `alignment_not_unique` (line 228 names the `__` form only).
8. The Schurch draw: WT drawn first, then Snf2, by `sample` from pools ordered by replicate number, with Mersenne-Twister, inversion and rejection sampling set explicitly; seeds 1630000 + 1000 n + d, d = 1 to 10 at n = 6 (KIT-297 3.4; line 455).
9. The two-of-three gold standard: calls in both directions or an undirected call (rounded fold change 0.00) make a gene grey; a gene absent from a published file counts as a missing significance (line 274 states the missing and 0.00 rules only). The hold-out analyses use WT as the reference level, DESeq2 `results()` at its defaults, voom on TMM-normalised `DGEList` counts, and the unrounded fold changes.
10. Unit ids (`qbatch-<batch>`, `qbal`, `qpair-<class>-<donor>`, `seqc-<site>`, `schurch-full`, `schurch-n6-d<d>`) and data set ids (`quartet_batch`, `quartet_bal`, `quartet_pairs`, `seqc`, `schurch_full`, `schurch_n6`).
11. Supplied controls: `ERCC-` named rows (and the SEQC flag) of the unit; SEQC's ratio-1 subgroup is "not applicable" because no ExFold table is an input.
12. `inputs.tsv` lists the 14 rows of 4.1 that `MANIFEST.tsv` holds as single files for this ticket (hashes and sizes exactly as there); `redistribution` is 4.1's (Schurch files `permitted`, where `MANIFEST.tsv` says `unknown`). Not listed: the construction scripts and `DE_tool_scripts/` (not MANIFEST rows of their own; the Zenodo archive is), the v0.2.3 files (not inputs, line 202), `exclude_badreps.lst` and the sample mapping (not in 4.1). The Bioconductor tarball is pinned by its current URL only here; the archive URL (KIT-295 3.2 item 4) is not in `MANIFEST.tsv`.
13. The name `buildTruth`: ticket 4.3 gives `buildTruth(per_batch_de, counts, passbatch, vote_min, detect_rule)` for the Quartet rebuild of gate F3 (line 220), while the harness contract names `buildTruth(data_dir)`; `prepare.R` defines the harness's, which reads the bound v0.2.4 reference, and writes no rebuild.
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
        "# KIT-163 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-163/ticket-snapshot.md`, ticket revision 1.10, "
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
