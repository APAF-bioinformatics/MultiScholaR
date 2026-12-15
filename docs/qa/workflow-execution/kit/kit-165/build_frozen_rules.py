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
    ("Authority: methods ledger rows, pooled decisions, VAL-11 verdict rules, VAL-13, VAL-16, VAL-33, VAL-47", 19, 19),
    ("Standing rules (release branch, no product change, private feature-level tables)", 21, 23),
    ("1.1 verified facts F1 to F19 (counts, standards, simulated comparators, what the simulations' rules judge)", 29, 53),
    ("2 gates G-L1 to G-L8 (including G-L7 and G-L8), their stop rules and the switch to the backup", 64, 83),
    ("3 bounded outcome and out of scope", 89, 106),
    ("4.1 inputs", 112, 124),
    ("4.2 reshaping, forced import settings", 126, 138),
    ("4.3 sample sheet", 140, 142),
    ("4.4 standards (declared lists)", 144, 154),
    ("4.5 truth", 156, 161),
    ("4.6 units (run sets), seeds, unit roles", 163, 180),
    ("4.7 the planted levels", 182, 195),
    ("5.1 estimands", 201, 210),
    ("5.2 arms", 212, 232),
    ("5.3 metrics", 234, 256),
    ("5.4 primary endpoint, regimes, readings, informativeness, expectations, secondary comparisons", 258, 302),
    ("5.5 uncertainty, 5.6 replicate type, circularity, leakage", 304, 314),
    ("5.7 threats to validity and their handling", 316, 334),
    ("5.8 what would falsify each claim", 336, 341),
    ("6 reproducibility (seeds, determinism, refused or incomplete units)", 345, 357),
    ("7.1 files (the pinned code)", 363, 374),
    ("7.3 gates, error classes, ceilings, platform", 429, 435),
    ("9 acceptance criteria", 447, 459),
    ("10 tests (definitions of the scoring quantities, the preparation and the formation rules)", 465, 479),
    ("11 the figures in force and the attempts and stop rules", 512, 514),
    ("12 ledger rows and the claim wording", 521, 529),
    ("14 decisions that are the owner's: answered, open (D7) and for information", 553, 579),
    ("21 revision row VAL-56: the RUV-III-C input record (ruv-input.tsv)", 765, 779),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md`. Nothing below is applied to the frozen text above; the later resolution of
each item is post-look. Registers and dates are those the ticket gives (section 22, readiness
revision of 2026-11-25, `audits/NOTE-validation-readiness-20261125.md`). Items are numbered A1 to A6,
B1 to B10, C1 and E1 to E23.

### A. Proposed texts and audit items not applied (section 22, "Needs its auditor or the owner (not applied)")

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| A1 | Route table and RUV expectations: F13, 5.2 and the expectations on the RUV arms (legacy Automatic's k and controls) predate VAL-182's upper bound on k; re-check once KIT-190's rule (VAL-185's outcome) and KIT-217's rule are chosen | 796 | auditor | open |
| A2 | The lipidomics route at the cut differs from F13 and 5.2 as written, by tickets scheduled before the release commit (KIT-190, KIT-196 merged, KIT-202, KIT-214, KIT-217, KIT-207, KIT-212, KIT-201; KIT-210's remedy or warning); exact text after KIT-190 and KIT-217 merge | 789 | coordinator | pending |
| A3 | VAL-162 both ways: proposed sensitivity text (features with zero residual degrees of freedom removed before `eBayes`, labelled, decides nothing); adopting it adds a reported quantity | 790, 797 | author's proposal for the auditor | proposed, not applied |
| A4 | Harness contracts at KIT-159 revision 1.23 (7.2 rows and the start condition; VAL-165); the ticket's contract citations (revisions 1.2 to 1.6) stand until re-checked | 788, 798 | auditor | open |
| A5 | KIT-217's gate clause (binding from its merge): G-L4 also records per assay the features the intensity filter keeps and how many it removes for missing values beside low intensity (`removed_missing`, `removed_low`); rule not yet chosen (VAL-184) | 789, 791 | coordinator | pending |
| A6 | If KIT-210's remedy replaces the zero-filled RUV-III-C before the cut, this ticket's RUV-III-C arms run on a different estimator from the one KIT-188 measured for the default ruling (the note's Q1) | 799 | owner | open |

### B. Pending gates and facts the ticket records as not yet met

| Id | Item | Lines | State |
|---|---|---|---|
| B1 | G-L1 inputs (fetch, hash twice in two jobs, compare with 4.1) | 72 | not run; hashes of the stage's inputs are those of `data/benchmark/public/MANIFEST.tsv` and `inputs.tsv` |
| B2 | G-L2 reshaping against F3 to F9 (block rows 212 / 342; named 209 / 342; unmatched 3 / 0; ambiguous 0; labelled 22 / 23; normalisers 12 / 12; delta_neg and delta_pos recorded) | 73 | not run; `prepare.R` writes `prepare-counts.tsv` so the runner can compare |
| B3 | G-L3 truth sources: Bowden's source table and licence recorded by hand; 30 SD6 entries drawn with seed 165992 compared by hand; Ghorasaini's table retrievable (HTTP 403 on 2026-11-23; `MANIFEST.tsv` lists it as not retrieved) | 74, 121, 122, 124 | open; consensus tables are not an input of this stage |
| B4 | G-L4 arms settable on the two-assay custom import at the release commit, including `supplied_controls` | 75 | not run |
| B5 | G-L5 standards: ITSD resolves exactly the declared normalisers per assay and `LBL_` rows stay features | 76 | not run |
| B6 | G-L6 cost against the ceiling of section 11 | 77 | not run |
| B7 | G-L7 published values: whether Supplementary Data 7's concentration sheets hold per-extract concentrations for the 64 runs and map one to one to an area row by name (decides `published_values` against `class_istd_reconstruction`) | 40, 57, 78 | not established; phase `pre`; the stage does not read the concentration sheets |
| B8 | G-L8 CC BY areas: whether Supplementary Data 7's 64 areas per row are identical to the deposit's for the 551 matched rows (decides which input, the supplement or the deposit, becomes the areas input; KIT-299 follows the gate) | 41, 57, 79 | not established; `prepare.R` computes the G-L8 cell counts and largest absolute difference (`areas_source = "auto"` picks the supplement only if they pass); the gate's own phase `pre` run is `pre-k165.R`, which does not exist |
| B9 | `release_commit`, KIT-159 acceptance criterion A1, the owner's RUV-default ruling after KIT-188, KIT-210's remedy, the measured factor f (G14 (c)), the lifecycle `blind.seed` and the coverage regimes' outcome (`ticket-coverage.tsv`, which decides the informativeness interval) | 350, 352, 264 to 266, 280, 487, 788 | not fixed at the freeze |
| B10 | Seeds of the stage's units are the ticket's (4.6): `165000 + 1000 s + i`, full splits 165900 to 165904; the lifecycle's own allocations i = 921, 922 are not used by KIT-299 | 176, 178 | stated; the unit counts per level for the stage are KIT-299's (ten each), not 4.6's counted 250, 60, 60, 30 (lines 169 to 172) |

### C. Owner decisions

| Id | Item | Lines | State |
|---|---|---|---|
| C1 | D7, the planted level's reading (descriptive by default; `accept_flagged` or 250 planted units are the owner's); the stage runs no planted level | 570 to 574, 578, 800 | open; owner's |

D5's wording (what stands beside the quoted 8.5 %) is "later by design, not open" (lines 563, 568).
Decisions D1 to D4 and D6 are answered (lines 559 to 564).

### D. Open audit findings

The closure tables (sections 16, 17, 18, 19, 20) record the findings of the plan audit, the closure check and the
second-round audit (`audits/AUDIT-KIT-165-plan-round2-20261123.md`, C01 to C11, line 591) as closed;
they were not re-read row by row for this record. The items still waiting for an auditor are A1, A3 and A4
(lines 796, 797, 798).

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. The column map of Supplementary Data 7 (4.2 step 2, line 131, says `220826.1_<well>` or `220826.2_<well>`, by plate and well). The headers of the supplement's area sheets read (header text and sheet structure only) are `220826.<1|2>_<neg|pos> repetiton_R<n>`: the plate token and the R number, no well. The preparation maps by R number and refuses (`k165_mapping_changed`) unless the plate token agrees with the R range (1 for R1 to R32, 2 for R33 to R64) and the 64 numbers are present.
2. The extent of the supplement's table. Each area sheet holds the repetition table (header row beginning `Name`) and, below it, calibration tables with their own `Name` header rows; 4.2 step 1 (line 130) says only "the neg/pos - analyte peak area sheet". The preparation reads the rows from the first `Name` header to the row before the next one, and keeps the supplement rows matched to a deposit block row (G-L2's "209 / 342 rows, no unmatched" for the supplement input, line 73).
3. "SD7 row number" (4.2 step 4, line 133): taken as the row index of the sheet read from cell A1 (the sheet row). Unverified without R.
4. The reading of "a value outside" the 64 columns for `k165_block_overlap` (line 130): a non-empty, non-zero cell in any other column of the deposit table.
5. `areas_source`: the ticket says the supplement if G-L8 passes, else the deposit (lines 79, 130). `prepare.R` implements both and defaults to `auto`, which applies G-L8's rule to the counts of both polarities (every matched cell equal after truncation and the largest absolute difference below 1). The supplement is needed for the names in both cases; a missing supplement stops the preparation.
6. Group labels `A` and `B` and the contrast written `B-A` (the harness reads a contrast as `<group>-<group>`); the ticket names the contrast `B_vs_A` (line 176).
7. The exact draw sequence of an allocation (4.6, line 176, says "draws by `sample.int` within plate" with the seed and `RNGkind`): plate 2 extracts R1 to R32, plate 3 R33 to R64; group A takes `3 + s` from plate 2 then `3 - s` from plate 3 (two draws in that order); group B then takes `3 - s` from the remaining plate 2 extracts and `3 + s` from the remaining plate 3 extracts. The full-set split (line 178): group A takes 16 from plate 2 then 16 from plate 3; group B is the rest. Each is one `sample.int` call on the plate's 32 (or remaining) extracts, in that order.
8. Unit ids (`lipid_s<s>-u<i>` with i to three digits, `lipid_full-sp<j>`), the set ids `lipid_s0` to `lipid_s3` and `lipid_full` (as KIT-299 and KIT-295 name them), the unit roles `draw` for allocations and `dependent` for full splits (line 180), and the default of ten units per level (KIT-299 3.1); the caller may pass other unit indices (for example the lifecycle's 921 and 922).
9. The `well` column of `design.tsv` (4.3, line 142): no declared input holds the wells (the factors listing is not an input, line 124); written as missing.
10. The key of a feature: 4.5 (line 161) says `<assay>:<feature_id>`; `featureKey(feature_id, arm)` has no assay argument, so the key is formed from a lookup of the feature id in the preparation's feature table (ids are enforced unique across assays, `k165_key_duplicate`). An id not found exactly (the importer may sanitise names) is looked up in its `janitor::make_clean_names` form; otherwise `unmapped`.
11. The truth table id is `null` (T-null); its `expected` is 0 for scored features and missing for standards (`excluded`, reason `standard`). No planted truth is built (T-planted is per unit and is not part of this stage).
12. The `import_values` input ids of the custom import (4.2, line 138 lists the settings, not the ids): taken from the harness fixture `valFixtureCell` (`driver.R:502-505`) and the structural pattern of `valOmicsScript` (`scripts.R`): `import-metabolite_id_col_custom` = `feature_id`, `import-annotation_col_custom` = `annotation`, `import-sample_cols_pattern` = `^S_R[0-9]{2}$`, `import-is_pattern` = `^ITSD_`; assay names through `assays`.
13. Standards (4.4, line 152): each declared name must resolve to exactly one row of the prepared table, else `k165_standards_unresolved`; both regioisomer rows are listed by name as the ticket lists them.
14. The control list of `supplied_controls` (KIT-295 4.6, KIT-299 3.1, line 385): every `LBL_` feature of the preparation (10 negative, 11 positive), matched to the identifiers of the pre-RUV state by feature id, then by annotation; unmatched controls are named in the returned table; `ruv-controls.txt` lists the preparation's own `LBL_` feature ids (one per line).
15. The planting helpers (4.7, lines 184 to 195) are written (`k165PlantScale`, `k165PlantDraw`, `k165Plant`) because 4.2 names them and the ticket reuses the file; the draw order (assay negative then positive, one `sample.int` per assay on the scored features, the first `ceiling(m/2)` drawn positive) is the preparation's. No planted unit is built; delta per assay is recorded in `prepare-counts.tsv`.
16. Rows of the counts file: the ticket's items (`block_rows`, `named`, `unmatched`, `ambiguous`, `labelled`, `normalisers`, `delta`, `delta_features`) and the preparation's own (`sd7_table_rows`, `scored_features`, `controls`, G-L8 `gl8_cells_equal`, `gl8_cells_unequal`, `gl8_max_abs_diff`, `areas_input_sd7`, `units`). `bowden_mapped`, `ghorasaini_matched` and `gl3_row_*` are not computed (they read truth sources).
17. The numbers in `prepare-counts.tsv` that the ticket gives as expected (F5 to F9, 4.7) are in `EXPECTED_COUNTS`; the file itself holds only measured values.
18. Unit files: `lipid_neg.tsv`, `lipid_pos.tsv` (4.2 step 7) with columns `feature_id`, `annotation` and the unit's `S_R<nn>` columns, values written as read; `design.tsv` and `contrasts.tsv` per unit.
19. Not built here (outside this work item): `pre-k165.R` (phase `pre`), `score-k165.R`, `k165PostCell` and `k165Pca`, `plot-pca-k165.R`, `coverage-k165.R`, the baseline arms' tables, `k165BowdenMap`, the declarations and `colmap.tsv` as a declaration file (the preparation writes a `colmap.tsv` into its work folder).
20. `tests/test-prepare.R` holds the preparation's tests (T165-1 to T165-5 and the preparation's refusals); T165-6 to T165-13 belong to `score-k165.R`, the coverage regimes and the hook.
21. The annotation of an unmatched or ambiguous deposit row is `UNANNOTATED_<feature_id>` (4.2 step 5, line 134); with the supplement input there are none.
22. The standards' roles `ITSD_` and `LBL_` are carried in the annotation only; the class column (`standard`, `endogenous`, `unannotated`) is the truth class of 4.5.
23. G-L8 as written (lines 41, 79, 130): rows are matched by equality of all 64 integer-truncated areas (F7), and G-L8 then asks whether the matched rows' cells are equal after truncation with a largest absolute difference below 1. For positive areas that holds by construction of the match, so what can still differ is the number of matched rows (F7: 209 of 212 negative, 342 of 342 positive). The preparation applies the rule as written (`areas_source = "auto"`), records the cell counts and the largest difference, and does not add a rule on the number of matched rows.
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
        "# KIT-165 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-165/ticket-snapshot.md`, ticket revision 1.10, "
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
