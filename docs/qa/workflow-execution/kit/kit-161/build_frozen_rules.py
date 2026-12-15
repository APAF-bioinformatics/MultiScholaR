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
    ("Authority: methods ledger rows VAL-1 to VAL-41 and the pooled decisions", 25, 30),
    ("2.1 data set: Cox et al. 2014, PXD000279 (design, replicate type, file, search, flags, species, published processing)", 36, 47),
    ("2.2 data set: IonStar, PXD057758 (design, replicate type, acquisition order, reprocessing, folders, FASTAs, published numbers)", 51, 65),
    ("2.3 the pre-look at IonStar outcomes: what was seen and the five required parts of its handling", 69, 89),
    ("2.4 the route under test, the action script, the predictions stated before any data", 95, 115),
    ("3 bounded outcome and out of scope", 119, 121),
    ("4.1 inputs, annotation rule, FASTA concatenation", 127, 141),
    ("4.3 preparation, truth builder, featureKey, inTaxon", 149, 153),
    ("5.1 to 5.4 estimands, guards, data sets, truth (IonStar share and fold, Cox), species of a key, limits, keys, design given to the workflow", 159, 218),
    ("5.5 arms, ill-posed RUV, circularity, upstream differences, the two baselines, the published arm and its reproduction check", 222, 268),
    ("5.6 metrics", 272, 298),
    ("5.7 primary comparisons, margins, decision rule, outcome table, expected outcome, falsification", 302, 341),
    ("5.8 uncertainty: run-level intervals, formation rule, coverage at four units, resolution, seeds", 345, 367),
    ("5.9 multiplicity", 371, 373),
    ("6 published anchors", 399, 405),
    ("7 reproducibility: inputs, environment, declarations, determinism, replay, provenance, logs, re-run", 409, 417),
    ("8.1 steps before the counted run, each with its stop rule", 425, 441),
    ("9 acceptance criteria", 445, 456),
    ("10 tests (definitions of the scoring quantities and the coverage generator)", 460, 462),
    ("11 chunks and the measured factor f", 485, 485),
    ("11 attempts and stop rules (the paragraph also holds budget history)", 487, 487),
    ("15 decisions that are the owner's: answered, open, for the owner's information", 555, 580),
    ("22 revision row VAL-56: the RUV-III-C input record (ruv-input.tsv) and the owner's ruling VAL-143", 796, 814),
    ("23 one-directional coverage (VAL-163 (1))", 818, 836),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md` (ticket revision 1.12). Nothing below is applied to the frozen text above; the
later resolution of each item is post-look. Registers and dates are those the ticket gives.

### A. Proposed texts not applied (section 24.3, register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| N1 | The legacy test and its prediction after KIT-201 (VAL-127, VAL-131): proposed rewording of the 2.4 DA-legacy row and of the 9.8 % and 38.5 % figures of the predictions to 10.1 % and 38.9 %; binds only after KIT-201 merges (the code at 0cf0e440 still calls `treat` without trend or robust) | 862 to 864 | auditor | proposed, not applied; the declaration states which text applies at the release commit |
| N2 | Resolution with `se_inflation` (VAL-137, VAL-165 (3)): proposed paragraph after 5.8's resolution table (lambda about 1.38 for P1; no division of the data's SE by lambda) | 866 | auditor | proposed, not applied |
| N4 | KIT-210's remedy before the cut (VAL-152 (7)): proposed sentence for 2.4 and section 22 on which RUV-III-C form the arms run at the release commit (the zero-filled form behind a warning, or KIT-210's remedy) | 870 | owner (the note's Q1) | open; owner's |
| N5 | Section 14 and 5.8 against KIT-159 revision 1.23 (checked as fact, not re-audited); section 14 was checked against revision 1.7 only | 872 | auditor | open |

### B. Pending gates and facts the ticket records as not yet met (sections 8.1, 9, 24.1; 2026-11-25)

| Item | Lines | State |
|---|---|---|
| KIT-159 acceptance criterion A1 (L1a, L1b, L2, L3; G1 to G6, G8, G10 to G15; G5 for every route; G13 in P1; the harness suite re-run after the last product merge) | 447, 844 | open; met only after the last product merge; no lifecycle or counted request before it (register CC3) |
| G14 (c)'s factor f (section 11's figure at f = 4; the counted `--chunks k`) | 485, 844 | unmeasured |
| Release-commit prerequisites: the plan's table (31 tickets marked yes on 2026-11-25, 15 not merged: KIT-190, 198, 200, 201, 202, 204, 212 to 219, 221; KIT-220 pending the owner's SD-5) | 845 | pending |
| The owner's RUV-default ruling reported by KIT-188 (VAL-84 (3), VAL-106 (4)) and KIT-210's remedy or the release's warning (VAL-152 (7)); no ticket exists yet for either branch | 845, 870 | pending, owner's |
| R0 (every input hashed twice in two jobs, the UniProt cache, `Pip1`'s hash and size), R0b, COV (coverage at four units, `tests/test-coverage-k161.R`), G-PIP, F1 to F9 (F8b included) | 425 to 441, 462 | none run; the ticket says `Pip1` was "never opened" (62), so its schema is unverified until F1 |
| `release_commit`, `taxon_id` (the taxon the accepted LFQ script leaves, 9606 unless the organism modal differs), the UniProt release, the annotated share of human accessions and the declared `annotation.min_share`, `k` of `--chunks` | 133, 135, 410, 485 | not yet fixed; set in R0, the lifecycle and the counted declaration |
| Whether the four-unit coverage test passes: if C4 fails, IonStar is descriptive and the owner is told | 349, 429 | open until COV runs |
| F1's count of `Cont_` rows in `Protein` and `Indistinguishable Proteins` (decision 7) | 204, 431, 573 | not yet counted; a non-zero count goes to the owner before the counted declaration |
| F2's count of 6,566 groups through `importMaxQuantData` (KIT-171, VAL-49) and its five positive-control counts | 432 | not yet counted |
| Cache over 5 MB: stop for the owner's re-hosting choice (KIT-159 D15) | 133 | contingent |
| The human annotated share below 0.5 for either data set: stop for the owner | 135, 427 | contingent |

### C. Owner decisions

| # | Decision | Lines | State |
|---|---|---|---|
| 7 | Only if F1 finds IonStar rows marked `Cont_`: are they excluded from scoring as `contam_` rows are (recommendation: exclude; expected void) | 573, 792 | open, conditional on F1 |
| 8 | IonStar's decision rule: keep the conjunction of rules 1 to 6 (the ticket implements this meanwhile) or adopt VAL-32's three separately classified statements as KIT-160 did; needed before the lifecycle declaration (pool X17, X24) | 574, 792, 868 | open |

Decisions 1 to 6 and KIT-177's order are answered (2026-11-23, VAL-25, VAL-26, VAL-27, VAL-33; lines 561 to 567). Section 15 also records optional readings the owner has not asked for (the frame-free slope beside G-slope, line 580).

### D. Open audit findings

The closure tables (sections 17, 18, 21, 24.2) record every finding of the registers `AUDIT-KIT-161-plan-round2-20261123.md` (C01 to C11, 2026-11-23) and the earlier `AUDIT-KIT-161` registers as closed. The items still waiting for an auditor are N1, N2 and N5 of 24.3 (lines 862, 866, 872) and the re-check of section 14 against KIT-159 revision 1.23 (line 513). The coverage test's upper limit of the pass band is stricter than KIT-159 revision 1.2's, kept on purpose (line 462).

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. Data set and unit ids. The ticket names `ion1`, `ion0`, `cox`, `ion1-full`, `ion1-d1` and `cox-d3` (5.2, S15, line 294) but not the ids of IonStar's split halves or of the lifecycle units. The preparation uses `<dataset>-full`, `<dataset>-d<r>` for leave-one-slot-out sets and `ion1-h12`, `ion1-h34` for the halves (replicates 1 and 2, 3 and 4); the lifecycle's reduced `cox` (H1, H2 against L1, L2) is `cox-d3` and its two `ion1` units are `ion1-h12` and `ion1-h34` (8.1 F7, line 438). Declaring `lifecycle_units` is the ticket's own declaration.
2. Group labels and contrasts: Cox groups `H` and `L`, contrast `H-L`; IonStar groups `A` to `E`, ten contrasts `<later>-<earlier>` with the primary `E-A` first, then `B-A`, `C-A`, `D-A`, `C-B`, `D-B`, `E-B`, `D-C`, `E-C`, `E-D`. The order of the ten is not stated (5.2 lists "all 10 pairwise; primary E vs A").
3. Sample names of the design are the experiment labels of the file (`H1` to `L3`; `A_1` to `E_4`), not run names sanitised with `janitor::make_clean_names`: the label-free readers take the sample name from the column header (`LFQ intensity <exp>`, `<sample> MaxLFQ Intensity`), and the ticket (4.3, 5.4) says "every run a sample" without naming a sanitisation.
4. Truth table ids. The ticket gives no ids (the harness wants one expected number per key per table). The preparation names them `<dataset>:<contrast>:<reading>`: `cox:H-L:human_constant`; `ion1:E-A:share`, `ion1:E-A:fold`, `ion1:E-A:total` (the total-protein frame of 5.3.1, a secondary reading), and likewise for `ion0`.
5. The class of a key whose expected value is not 0: IonStar's total-protein frame has a human expected value of log2((1 - p_j)/(1 - p_i)), not 0; those human keys are `changed`, E. coli keys are `changed` in every reading, human keys `null` where the expected value is 0 (4.3 and 5.3.1 do not say).
6. Precedence of the exclusion reasons of 5.3.3 when a row has several (decoy flag, contaminant flag, `REV__` or `CON__` member, site-only flag, header missing, species): the preparation takes the order of this sentence; the flags are also written as columns of `key-species.tsv`, so counts per reason that do not depend on the precedence can be made. For IonStar the organism test comes before the `contam_` test (the order in which 5.3.3 states them).
7. A Cox row whose headers hold a human token and a token of neither species: 5.3.3 says "every header token" human or E. coli; the preparation reads it as `excluded` with the reason "member of neither species" (not `ambiguous`, which it keeps for human together with E. coli).
8. `Fasta headers` tokens are split on `;`; a row's majority members take the header at their position among `Protein IDs` when the header count equals the `Protein IDs` count, all headers when it equals the majority count, and any other count is "header missing" (5.3.3, "a truncated list"). The file's real layout cannot be read on the writing machine.
9. IonStar's `Indistinguishable Proteins` is split on commas, semicolons and blanks; a member's species is read from the entry-name suffix after the last underscore (`HUMAN`, `ECOLI`); any other suffix is another species (5.3.3 "a member of another species' entry-name suffix"). The field's real delimiter is not shown by the ticket.
10. Units subsetting: a leave-one-slot-out, half or lifecycle unit's import file is the full file with the per-sample columns of the omitted samples removed (Cox: columns ending in a blank and the sample label; IonStar: columns starting with the sample label and a blank); every row is kept. The full unit's import file is the member copied unchanged (4.3).
11. `annotation.accessions` handed to the harness: the distinct accessions of the whole imported table (Cox: from `Majority protein IDs` of rows without a `Reverse` or `Contaminant` flag, `REV__` and `CON__` entries dropped, isoform suffix removed; IonStar: `Protein ID`, isoform suffix removed), split on `;` (4.1 defines `inTaxon` on feature identifiers and the share over human accessions).
12. `inTaxon` accepts only the taxon 9606 (4.1: "9606 unless the organism modal's confirmed organism differs").
13. The baseline input table is written for every unit (4.3, 5.5.4): the deposited quantities unchanged, by row key; for `cox` only rows with none of `Reverse`, `Contaminant`, `Only identified by site` marked, for IonStar every row. The `published` arm's input is the same table with `key-species.tsv`; the arm's code is the ticket's and not written here.
14. Raw-file names of IonStar (column `file` of `experiment_annotation.tsv`) are carried in `design.tsv` as `raw_file`; the preparation does not decide whether they show an acquisition order (F1, line 431; KIT-296 3.2 for the nuisance factor).
15. `ion0` (`NoPip`) is built only if asked for; the KIT-295 stage does not run it (KIT-296 3.2).
16. The supplied controls of the stage: human keys of the pre-RUV state that map to one key of species human and truth status scored; the constant component of both data sets is the human background (KIT-295 3.3 item 2, 4.6). The ticket (KIT-161) names no control list.
17. File name `prelook.md`. KIT-295 7.3 names `prelook.md` as the stage's record in this folder; the ticket's own 2.3 item 1 also calls its record `prelook.md` (written in R0, line 73). Both cannot hold the name; which one is renamed is for the ticket's declaration to settle.
18. The harness's `featureKey(feature_id, arm)` carries no data set and the ticket has three; the preparation adds an optional third argument `dataset` and a `useDataset()` call, and `suppliedControls(feature_ids, dataset)` takes the data set. The ticket does not say how a scoring call names its data set.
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
        "# KIT-161 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-161/ticket-snapshot.md`, ticket revision 1.12, "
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
