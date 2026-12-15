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
    ("Authority: the owner's answers, methods ledger rows and pool rows (the paragraph also names revision history)", 19, 19),
    ("Standing rules", 21, 23),
    ("1.1 verified facts (F1 to F15: the archive, the ratio reference and its conversion, controls, batches, the workflow)", 33, 51),
    ("1.2 not verified, each one a gate", 55, 59),
    ("2 gates: phase order, gate table G-M1 to G-M8, no backup", 65, 80),
    ("3 bounded outcome, scope of the claim, out of scope", 86, 106),
    ("4 data and provenance: inputs, reshaping, sample sheet, name matching, truth, sets, arms, seen before the declaration", 112, 200),
    ("5 scientific design: estimands, metrics, primary endpoint and decision rule, secondary analyses, replicate type, threats, falsification", 206, 313),
    ("6 reproducibility", 319, 328),
    ("7.1 files", 336, 344),
    ("7.3 gates, error classes, ceilings, platform", 396, 399),
    ("9 acceptance criteria", 412, 424),
    ("10 tests (ticket tests T166-1 to T166-13, regression scope)", 430, 446),
    ("11 budget: the formula on the measured factor f", 452, 452),
    ("11 rules: no reduction rule, stop at the projection, attempts", 477, 477),
    ("13 risks and mitigations (stop rules)", 499, 510),
    ("14 decisions that are the owner's (decided, answered, open: none, information)", 518, 540),
    ("21 revision row VAL-56: the RUV-III-C input record (ruv-input.tsv) and the owner's ruling VAL-143", 765, 780),
    ("Addendum 2026-11-25: the standard pattern is entered as an empty box", 805, 805),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md` (ticket revision 1.11, 805 lines). Nothing below is applied to the frozen text
above; the later resolution of each item is post-look. Registers and dates are those the ticket
gives. KIT-298 is the stage ticket for this data set; where a point rests on it and not on the
snapshot, the item says so.

### A. Proposed texts and re-checks not applied (section 22, "Needs its auditor or the owner", register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| A1 | Route and arms against the cut: KIT-190's upper bound on the automatic k (VAL-182, VAL-185; affects `ruv_legacy`), KIT-196, KIT-202, KIT-214, KIT-217's filter rule (not yet chosen, VAL-184), KIT-207, KIT-212, KIT-210's remedy or warning on RUV-III-C (VAL-152 (7)); F14 and 4.7 stand as frozen until the auditor re-checks them | 791, 798 | auditor | open |
| A2 | Resolution with `se_inflation` (VAL-165 (3)): proposed paragraph for 5.3 (the jackknife intervals of the g = 14 regime are valid and wide, mean SE 1.29 for accuracy and 2.02 for threshold times the true SD, symmetric changes only); whether it alters the stated power of "no worse" and "harm shown" is the auditor's reading | 793, 799 | auditor | proposed, not applied |
| A3 | Harness contracts at KIT-159 revision 1.23 (VAL-165): 7.2's rows and the start condition re-checked against it, in particular G5 and row 34's post-cell hook; the ticket's contract citations remain at revision 1.6 | 790, 800 | auditor | open |
| A4 | KIT-217's gate clause (its 5.12): G-M6 also records, per assay, the features the intensity filter keeps and how many it removes for missing values beside low intensity; the declaration states the rule and its two settings; binding from KIT-217's merge | 792 | coordinator | pending KIT-217's merge |
| A5 | If KIT-210's remedy replaces the zero-filled RUV-III-C before the cut, `ruv_legacy` and `ruv_calibrated` run on a different estimator from the one KIT-188 measured for the default ruling (Q1 of the note) | 801 | owner | open, owner's |

### B. Pending gates and facts the ticket records as not yet met

| Item | Lines | State |
|---|---|---|
| G-M1 to G-M8 (inputs and truth, batches, matching, controls, cost, arms, laboratory standards, simulated regime): none has been answered at the freeze; each has a stop rule | 65 to 76 | open; answered in the record phase, the lifecycle and T1, after this record |
| G-M2b, the batch that built the reference: read by hand from the paper and every additional file; "not documented" is the expected outcome (F6) and batch 1 is then the labelled assumption; a named batch j* replaces batch 1 in 4.6 before the lifecycle declaration | 70, 173, 534 | open, answered at the record phase |
| G-M2a, batch membership b = ceiling(NN / 3) of the 180 T-L4 runs, verified when all 15 T-L4 SNR values reproduce within 0.05 dB | 44, 55, 70 | inferred (F9), not verified |
| G-M7, whether the paper names `Thymine-d3` (T-L5) or `IS` (U-L2) as internal standards; the standard pattern is empty for every laboratory unless it does | 75, 805 | open, read by hand at the record phase |
| KIT-159 acceptance criterion A1 not met; no lifecycle or counted request of this ticket before it (plan rule "KIT-159 merged is not KIT-159 accepted") | 790 | open |
| Release commit: every ticket marked yes in the plan's table merged (31 by the recount of 2026-11-25), the owner's RUV-default ruling after KIT-188 (VAL-84 (3), VAL-106 (4)) and KIT-210's remedy or the warning (VAL-152 (7)); no ticket exists yet for either branch of KIT-210 | 322, 789 | pending |
| T166-9's multiplier c, the regime of G-M8 and the one-sided miss at each bound; c above 5.07 for a measure makes that measure descriptive and withholds "no worse" for both designs, with the owner told before the counted declaration | 76, 255, 440 | not run |
| The measured chunk factor f (KIT-159 G14 (c)) and G14 (a) on this ticket's route; figures are given at f = 4 and serial | 353, 452 | unmeasured |
| Whether the post-cell hook finds the corrected object of the factor-in-model arms (G-M6); if not, Q4 and Q5 for those arms are "not measured" | 74, 277 | not run |
| The `members` list of the archive (264 members with size and SHA-256, KIT-159 row 26), the MetQC R files `CountSNR.R`, `CountRC.R`, `MapIDs.R` and the hashes of the other MetQC data files: "recorded in the record phase" | 119, 120 | not recorded at the freeze |

### C. Owner decisions

The ticket states "Open: none" (line 536); D1 to D3, D5, D6, KIT-159's D16 and the reference-batch question are answered (lines 520 to 534). The only owner item attached to this ticket is A5 above, and the release commit's RUV-default ruling (line 789).

### D. Open audit findings

The closure tables (sections 16, 17, 20, 22) record every finding of the registers `AUDIT-KIT-166-plan-20261123.md`, `AUDIT-KIT-166-plan-closure-20261124.md` and `AUDIT-KIT-166-plan-round2-20261123.md` as closed. The items still waiting for an auditor are A1, A2 and A3 (lines 798 to 800). The "Q8 informative only if" threshold of 12 of 15 designs is stated as a declared threshold, not a test (line 275).

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. **Set and unit ids.** The ticket names `L1` to `L15`, `K_jk`, `A15`, `Z168`, `Z156`, `H1a/b` to `H10a/b`, `B1` to `B22` and `C(s, i)` (lines 160 to 167) and does not give file-safe ids or the columns of the unit table. The preparation uses `L<jj>`, `K<jj>_<kk>` (j below k), `L<jj>-del<kk>` for the deletion rows, `A15`, `Z168`, `Z156`, `H<ii>a`, `H<ii>b`, `B_<lab>_<bb>` and `C<s>_<ii>`, with the columns of the harness template `units.tsv`.
2. **Contrast and truth ids.** Groups are the material codes `D5`, `D6`, `F7`, `M8`; the contrasts are `D5-D6`, `F7-D6`, `M8-D6` (the ticket writes X minus D6); one truth table per contrast named by the contrast id, holding both the ratio reference (class `reference`, expected theta) and the controls (class `spike`, expected 0), every other key class `other`, not scored (4.5, lines 152 to 154, does not say how the two truths are tabled).
3. **Reading of Additional file 2.** Sheets `Table S1` to `Table S5`, the title in row 1 and the header in row 2 (checked on the laptop from the file's header cells only), columns `HMDB ID`, `Metabolite name`, `Fold change`; Table S1's column `External controls`. The ticket does not give the layout.
4. **Matching of the eleven controls.** Table S1 holds names and amounts, no HMDB identifier; a control is the deposited feature whose normalised name (lower case, characters outside a to z and 0 to 9 removed, the normalisation of 4.4 rule 2) equals the normalised control name. A control feature absent from `MetInfo` and from the reference is given status `ok` with key `name:<normalised name>` (without this it would be `unmapped` and never scored, though 4.5's T-spike scores it). A control that is also a reference entry keeps class `reference` and is dropped from the control set (G-M4's stop rule, line 72); a control that is `ambiguous` under 4.4 rule 1a stays so (rule 1c).
5. **Classes of identifier under 4.4 rule 1a.** "A six-digit identifier" is taken as `^(HMDB)?[0-9]{6}$`, "a composite identifier" as one containing `/`, "an Unknown identifier" as one starting `Unknown`; a `MetInfo` name whose identifier is missing is `ambiguous` (reason `identifier_missing`); a name absent from `MetInfo` that equals more than one distinct reference identifier after normalisation is `ambiguous`; `MetInfo` rows named `NA` are not used for matching. None is stated.
6. **The `duplicate` marker (rule 4).** `k166MapNames` returns `duplicate` for two deposited names, or one name repeated in a table, that share a key. The harness's `featureKey` vocabulary is `ok`, `unmapped`, `ambiguous` and the harness itself marks a key reached by two features of one arm as `duplicate`, so `featureKey()` returns `ok` for them; the status `duplicate` is in the per-set `mapping.tsv` and its counts.
7. **`featureKey` and the universe.** The key of a deposited name does not depend on the set (rules 1 to 3); `featureKey()` reads one lookup over every deposited name of the archive, the universe `features` is every (laboratory, deposited name) pair with the laboratory as the assay, and a feature id not in the lookup is `unmapped`. Whether the workflow's feature ids equal the deposited names (the shipped duplicates step may rename a repeated name) cannot be checked without running the workflow.
8. **The mapping hash** (4.4 rule 6) is the SHA-256 of the set's `mapping.tsv` text; `k166_mapping_changed` is raised when an expected hash is passed and differs. The ticket does not define the hash.
9. **Draw conventions.** `k166Splits`: the half `a` is the sorted first seven of `sample(pool, 7)` under the seed `166100 + i`, `b` the rest; the pool is the 14 batches other than the reference batch (2 to 15 under the assumption). `k166Confounded`: the eight batches are `sample(pool, 8)` under `166200 + i`, side H is the first four drawn and L the last four; the run draw under `166300 + 100 s + i` visits materials in the order D6, D5, F7, M8 and sides H then L, and for D6 at s = 0 and s = 2 draws one run per batch before the rest (4.6, line 167, fixes the allocation and the seeds, not the order of the draws). The result rests on R's default generator and sampler as pinned (R 4.6.1).
10. **Which C sets.** 4.6 gives s in 0, 2, 4 and i = 1 to 15 (line 167); KIT-298 (not in this snapshot) runs s = 0 and 2 with i = 1 to 10, and the H splits as its set `tl4_h`. `prepareInputs` takes `c_levels` and `c_n` (default the ticket's); the runner passes KIT-298's.
11. **Design B.** The technical-replicate declaration is `tech_rep_group = b<bb>_<material>` with `replicates` the rank of the batch among the group's batches in the set (the helper of the harness reads it as the replicate number of the set); the ticket says only "the three runs of a material in a batch declared technical replicates of a batch-level unit" (line 189). The runner-facing design A carries `sample`, `group`, `batch` (and `side` in the C sets), no `tech_rep_group`.
12. **Import settings.** Route id `metab_lc` (the three metabolomics route ids run one script); assay named after the laboratory (`tl4`); `import-metabolite_id_col_custom` `metabolite`, `import-annotation_col_custom` `hmdb`, `import-sample_cols_pattern` `^<lab>_b[0-9]{2}_`, `import-is_pattern` empty (line 805). The input ids are those of the harness's fixture cell; not checked against the app.
13. **Table layout.** Values are written as the deposited text (no reformatting), rows sorted by name then occurrence, the column `hmdb` holds `MetInfo`'s single identifier for the name (or the reference's under rule 2) and is empty otherwise (4.2 item 3 says "annotation (4.4)").
14. **Laboratory codes and batches.** `tl4` for `T-L4` (hyphen dropped, the form of 4.2 item 2's example); batch = ceiling(NN / 3) for every laboratory, so U-L3 has two batches and the 22 B sets follow; for the other laboratories this is not stated.
15. **G-M1's comparison with `MetReference`** (134 shared, signs, 0.17) is written as counts in `prepare-counts.tsv` and refuses nothing; only the counts 47, 44, 51, 92, 142 and `|v| < 1` refuse (T166-5). `members` of `inputs.tsv` is empty: the archive's SHA-256 pins every member and `prepare.R` reads the archive; the record phase writes the per-member list.
16. **Files not listed in `inputs.tsv`.** `multibatches_rawdata.rda`, `DESCRIPTION`, `LICENSE.md` (in MANIFEST for this ticket, not in 4.1's table) and the MetQC `program` rows (no MANIFEST row).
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
        "# KIT-166 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-166/ticket-snapshot.md`, ticket revision 1.11, "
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
