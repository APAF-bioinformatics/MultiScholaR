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
# Excluded: the front matter and the revision narrative of the opening paragraph (19), the history
# (17), the closure tables of sections 18 to 22, 25 (readiness facts; its proposed texts are listed
# in the last section), 26.2 and 27.1 (closure tables) and the risk table (14).
RANGES = [
    ("Authority: methods ledger rows VAL-1 to VAL-41 and the pooled decisions", 23, 30),
    ("2.1 data set: design, truth facts, deposit, the F0 question, the channel layout, replicate type, MSstatsTMT version", 36, 52),
    ("2.2 the importer and the route (QC, DA formula, design-step log2, mixed-species import, the help-text discovery)", 56, 67),
    ("3 bounded outcome and out of scope", 75, 77),
    ("4.1 inputs, the workflow FASTA, the licence gate F1", 83, 94),
    ("4.2 during a run: declared outputs", 98, 98),
    ("5.1 the primary roll-up R0 (R1 to R11), the technical runs, the reference channels", 102, 120),
    ("5.2 sensitivity variants, the declared reading and the regime k162-wr", 124, 138),
    ("6.1 estimands", 148, 154),
    ("6.2 design given to the workflow", 158, 158),
    ("6.3 truth (amounts, classes, stop rule)", 162, 182),
    ("6.4 keys", 186, 186),
    ("6.5 arms and comparators, RUV well-posedness, refusal scoring, circularity", 190, 207),
    ("6.6 the published arm (MSstatsTMT) and its reproduction check", 211, 224),
    ("6.7 metrics, margin, primary family and its gate, published and RUV families, uncertainty, multiplicity", 228, 337),
    ("6.9 what each outcome lets the paper say", 366, 384),
    ("7 published anchors", 388, 392),
    ("8 reproducibility and 8.1 steps with stop rules (F0 to F8, MS)", 396, 426),
    ("9 engineering design (files, prepare.R contract)", 430, 442),
    ("10 acceptance criteria", 446, 457),
    ("11 tests", 461, 461),
    ("12 verification and experiment budget: rows, chunks, one correction pass", 467, 478),
    ("12 chunks and the measured factor f", 486, 486),
    ("12 one lifecycle, one counted run, stop at the ceiling", 488, 488),
    ("13 deliverables: ledger rows", 493, 493),
    ("15 needs from KIT-159: table header", 515, 516),
    ("15 row 20b: coverage of the jackknife and its licence", 533, 533),
    ("15 row N4: feature_interval_decides", 549, 549),
    ("16 decisions already taken, the owner's answers, open decision 8", 555, 577),
    ("16 conditional items and the open owner questions", 584, 586),
    ("23 revision row VAL-56 (KIT-185): the RUV-III-C input record", 785, 795),
    ("24 the confirmatory cell's result (VAL-176)", 799, 818),
    ("26.1 the owner's decision VAL-194", 863, 868),
    ("27.2 what did not change", 914, 914),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md`. Nothing below is applied to the frozen text above; the later resolution of
each item is post-look. Registers and dates are those the ticket gives. The ticket is at revision
1.14 (front matter, line 13; written 2026-11-25). Section 25.3's proposed texts are not in the
frozen blocks above; they are listed here.

### A. Proposed texts not applied (section 25.3, register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| A1 | N1: the legacy test after KIT-201 (VAL-127, VAL-131): proposed rewording of 2.2's legacy `runTestsContrasts` sentence (treat with trend and robust, as the calibrated design); binds only after KIT-201 merges; no figure of the app's legacy panel enters this ticket's text | 844 | auditor | proposed, not applied; at 0cf0e440 the code still calls treat without them |
| A2 | N2: KIT-210's remedy before the cut (VAL-152 (7)): proposed sentence for 2.2 and section 23 on which RUV-III-C form the `legacy` and `calibrated` arms run at the release commit (KIT-210's remedy or the zero-filled form behind the warning) | 846 | owner (the note's Q1) | proposed, not applied; no ticket exists yet for either branch (827) |
| A3 | N3: section 15, the declaration templates (9) and 6.7 against KIT-159 revision 1.23 (checked as fact, not re-audited; section 15 was checked against revision 1.7) | 848 | auditor | open |
| A4 | N4: decision 8 (pool X19), the RUV family's comparisons of null calibration; the ticket implements option (a) | 850, 570 to 577 | owner | open |
| A5 | 26.3's five unspecified items of the sequence (the meaning of "favourable", what is printed when the sequence stops, the false-rate bounds at 95 %, the harness declaration, the rewording of 6.7 and 6.9): answered by Re-audit 1 and applied in revision 1.14 (27); kept as written for the record | 885 to 892 | auditor | closed in revision 1.14; listed so that the closure is visible |

### B. Pending gates and facts the ticket records as not yet met

| Id | Item | Lines | State |
|---|---|---|---|
| B1 | Gate F0: whether a Proteome Discoverer protein export is deposited in MassIVE RMSV000000265. The ticket records "Not established" (45) and the stop rule: found means stop before the declaration, for the owner's decision, treated as a redesign with `R0` kept as a declared secondary (410; decision 1, 561). The benchmark folder `data/benchmark/public/proteomics_tmt_PXD015258/RMSV000000265_byProteomeDiscoverer/` holds a file named `ControlMixture_PD_MS3_proteinAbundance_byProteomeDiscoverer.csv`, and its `MANIFEST.tsv` note reads "AUDIT-KIT-162 A09: a PD protein export exists"; the ticket text does not mention that the file was retrieved. Whether this answers F0 as "found" is the owner's, and nothing here decides it | 45, 410, 561 | open; the stage computes from the PSM export as KIT-296 3.3 names it and does not read the protein export |
| B2 | Gate F1: the licence shown for MSV000084264 and its redistribution status (the two MassIVE FASTAs are `not_permitted` until F1 records a licence permitting redistribution; with any other licence the UPS entries are built from the CC0 human FASTA and the PSM file's accessions, and the accuracy subset by the data rule) | 88, 89, 92, 411 | pending; `MANIFEST.tsv` shows "none stated in the MassIVE listing", redistribution "unknown" |
| B3 | Preparation phase outputs F2, F2b, F5, F7 and MS (phase `pre` tables, `feasibility.md`, `rollup-hashes.tsv`) and the commit that pins them; F7's count of positives fixes n_P and decides whether the margin 0.125 holds (33 to 48) or returns to the owner | 406 to 416, 564, 584 | not produced |
| B4 | Lifecycle steps F3, F4, F4b, F6 (including the identity comparison of the marker's unique set with the paper's 21, which selects the source of the accuracy subset, stated in the counted declaration) and F8's projection (stop above 280 minutes for the `R0` full request) | 177, 418 to 426 | not run |
| B5 | KIT-159's acceptance criterion A1 (open): no lifecycle or counted request until its `outcome.md` records A1 as met, which is possible only after the last product merge before the release commit (register CC3) | 449, 826 | open |
| B6 | Release-commit prerequisites: the plan's table (31 tickets marked yes on 2026-11-25, 15 not merged: KIT-190, 198, 200, 201, 202, 204, 212 to 219, 221; KIT-220 pending the owner's SD-5), the owner's RUV-default ruling on KIT-188's figures (VAL-84 (3), VAL-106 (4)), KIT-210's remedy or warning (VAL-152 (7)) | 827 | pending |
| B7 | `release_commit`, the UniProt release recorded by the record phase, the counted `--chunks k` and G14 (c)'s factor f | 90, 397, 486 | not fixed |
| B8 | The ticket regime `k162-wr` (its generator `tests/coverage-k162-wr.R`) must pass before the counted declaration; if it fails the roll-up reading is descriptive | 138, 439, 471 | not run |
| B9 | If F8 reports more than 100 added minutes in row C the owner is told before the counted declaration (ceiling at most 213.0 core-hours) | 480 | contingent |
| B10 | The declaration: the ticket may write it, quoting cell C4e-171 for P1 and DI10K for the guards, and "the declaration is audited before it is sent"; `score-k162.R` is pinned by the lifecycle declaration after Q-1 and Q-2 are answered | 818, 586, 826 | not written |
| B11 | The hook for the revision row of section 23 (`kit-162/ruv-input.tsv`) is added before the ticket's declaration commit | 795 | not written |

### C. Owner decisions open

| Id | Item | Lines | State |
|---|---|---|---|
| C1 | Q-1 (decision 8, pool X19): keep the RUV family as three P1 comparisons at 98.33 % with each design's null rejection share printed beside (option (a), implemented) or add a classified between-design difference in null rejection share (option (b), six comparisons at 99.17 %, a new margin 0.025); to be answered before the lifecycle declaration pins `score-k162.R` | 570 to 577, 586, 920 | open |
| C2 | Q-2: whether P1 is classed only when both the arm's and the comparator's full-design P1 lie in [0.4, 0.8] and otherwise printed with both intervals and no class; to be answered before the lifecycle declaration pins `score-k162.R` | 586, 921 | open |
| C3 | Q-3 with Q-7: keep the margin 0.125 and its 97.5 % derivation for every family (the auditor's recommendation) or re-derive the primary steps' margin at 95 %; and whether, if F7 counts fewer than 33 or more than 48 spiked proteins, the margin is set by the same rule without asking again | 586, 922 | open |
| C4 | The owner's information O1 to O3 (UPS lists under VAL-47; QC guided not enforced; shared null contamination) | 580 to 582 | information, no decision asked |

### D. Open audit findings

The closure tables (sections 18 to 22 and 27) record every finding of the first audit `AUDIT-KIT-162`, of the closure check `AUDIT-KIT-162-plan-closure-20261124.md` (2026-11-24) and of `AUDIT-KIT-162-plan-round2-20261123.md` (2026-11-23; C01 to C10, N1) as closed, and the finding-by-finding closure of the declaration draft register `audits/AUDIT-KIT-162-declaration-draft-20261125.md` (2026-11-25; K162D-01 to -09 and Re-audit 1 R1-01 to R1-07) as applied in revisions 1.13 and 1.14 (604, 877 to 880, 898 to 911). The items still waiting for an auditor or an owner:

1. The declaration's re-audit before it is sent (818, 826, 898).
2. N3: section 15 and the templates against KIT-159 revision 1.23 (848).
3. N1: the legacy test's wording after KIT-201 (844).
4. R1-04, the false-`worse` family bound under the sequence (0.0288, nominal 0.10), "for the owner's next batch" (907).

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. Dataset and unit ids. The ticket names `R0-full`, `R0-m1` to `R0-m5`, `l30` and `l30-m3` (331); KIT-296 names the sets `tmt` and `tmt_tech`. The preparation uses the ticket's unit ids, `tmt` for the data set of the roll-up variants and `tmt_tech` for the per-injection set, with the unit id `tmt_tech-full`. The ticket does not state them.
2. The order of the six contrasts. 6.2 and 6.3 name the six and the primary `L1 - L05` (158, 168); the preparation lists the primary first and the rest in the order of the table of 6.3.
3. The unit table. `units-R0.tsv` has the columns `unit`, `unit_role`, `group_of`, `class`, `mixtures` (the ticket gives the roles and `group_of`, 331); a deletion unit is built from a fresh design of the remaining mixtures (the plex is one batch, two replicates per group), not through `valUnitsDropReplicate`, so that the importer's batch numbers b1.. follow the files of the unit.
4. The spectrum file name. R1 names `Mixture{m}_{t}.raw` (106) and 2.1 says the annotation's `TechRepMixture` equals the `_01`..`_03` suffix (48); the preparation tolerates a folder, a label before `Mixture`, a missing zero and a missing `.raw`, and refuses any name that does not end in `Mixture<1..5>_<1..3>`.
5. The annotation's strings. `Channel` is read as `126`, `127N`, ... `131` and `Condition` as `Norm`, `0.125`, `0.5`, `0.667`, `1` (48); a layout with other strings, a repeated or missing (mixture, run, channel), or different conditions for a (mixture, channel) in its three runs is refused.
6. The sample and run names. The importer names a run `b<k>_<channel>_<sample>` (56, 116: `Abundance: F1: <channel>, Sample`); the preparation takes the literal `Sample` of R11, k the file's index in `list.files` order (`mixture1.tsv` ... `mixture5.tsv`; for `tmt_tech`, `mixture<m>_run<t>.tsv`, 15 files), and the design's sample name as `janitor::make_clean_names` of the run (the function the import page applies). The ticket does not give the sample part of the header.
7. The per-injection roll-up (KIT-296 3.3, RD-17; not in this ticket). R1 to R8 apply unchanged and R9 sums within one (mixture, run) instead of over the three runs of a mixture; whether the rule applies unchanged is not checked (KIT-296 names a gate F-T). The technical-replicate unit is the (mixture, channel) pair; the design columns `tech_rep_group` and `replicates` are those the harness's design helper reads; `replicates` is the unit's index within its group. The batch of the importer is the injection (15 batches), the plex is carried in the `mixture` column.
8. UPS and HeLa class of a PSM before R4. A `Protein Accessions` string with any accession ending `ups` is UPS (the ticket counts "by class (UPS, HeLa)", 102, and defines a UPS accession as one that ends in `ups`, 176).
9. Missing values at the cuts. A missing `PSM Ambiguity` is not "Rejected" (kept); a missing `Marked as` is not UPS; a missing interference value is kept by `R0` and dropped by `R1-50` and `R2-30` (stated for `R1-50` at 126); a missing `Average Reporter S/N` is dropped by `R3-sn`; a reporter value of 0 counts as missing for R8 and its variants (R8 says "present and > 0", 113); `R5-partial` counts the positive reporters; `R6-present` keeps a PSM with at least one positive reporter and gives a protein a missing channel where no PSM has it.
10. The row set of the truth evidence. The marker (`Marked as` containing "UPS Unique") is read on the single-accession PSMs and the rule ("the base accession is also seen for a PSM") on every accession of every `Protein Accessions` string, both on the rows left after R2 and R3 (177 names that row set for the rule only).
11. The source of the accuracy subset. The truth tables carry the flags `unique_marker`, `unique_rule` and `unique_fasta` and a column `accuracy_positive` for the source named by the call (default `marker`); the source the ticket's order selects is stated in the counted declaration after F6 (177, 425).
12. The stop rule of 6.3 (fewer than 15 scored positives for P1 in `R0`; checked in F7, 180, 415) is enforced as a refusal in `buildTruth` and `prepareInputs` (`val_truth_invalid`).
13. `annotation.accessions` handed to the harness: the distinct accessions of the PSMs with `# Proteins == 1` (the set of the UniProt cache, 90), not the keys of the tables.
14. The workflow FASTA. The fallback is the default (4.1: the deposited UPS file only if F1 permits it); the UPS entry is the human entry of the base accession under `>sp|<base>ups|<entry name>_UPS <description>` (92); a UPS accession whose base is not in the human FASTA is recorded and has no entry. The deposited file is used only when it holds every UPS accession of the PSM file.
15. The route and import tool of the harness are `prot_tmt` and `pd_tmt` (harness route table `scripts.R`); the forced `mixed_species_fasta` is returned by `workflowCall` (65); `technical_replicates` is TRUE for the `tmt_tech` unit only.
16. `inputs.tsv` holds the three inputs of 4.1 that have an `https://` URL in `MANIFEST.tsv`. `Sigma_UPS.fasta` and `UPS1_unique.fasta` are listed in `MANIFEST.tsv` with `ftp://` URLs, which the harness's manifest validation refuses, and with an unknown redistribution status; they are not in `inputs.tsv` (4.1 gives them `optional = TRUE` in `draft-inputs.tsv`, a ticket file not written here). The `uniprot_cache` row is built by the record phase and has no URL or hash. All three rows are `commit = FALSE`; `fasta_human` is assigned to the dataset directory `zenodo14767905` with the other two.
17. Not written here, because they belong to the ticket's own phases and not to the stage: the phase `pre` check functions F2, F2b, F5, F7 and MS, the check of a roll-up table against `rollup-hashes.tsv` in later jobs (the hashes are written), `score-k162.R`, `published-k162.R`, `tests/coverage-k162-wr.R`, the declarations, `draft-inputs.tsv`.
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
        "# KIT-162 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-162/ticket-snapshot.md`, ticket revision 1.14, "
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
