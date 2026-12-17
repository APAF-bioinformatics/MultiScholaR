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
    ("Authority: methods ledger rows VAL-1 to VAL-14 (protocol, RUV arms, scoring-code pin, primary comparison)", 25, 32),
    ("Authority: pooled decisions M1 to M9 and the RUV vocabulary", 37, 37),
    ("2.1 data set: table header", 43, 44),
    ("2.1 data set: mixes, loads, runs, run-name pattern, acquisition order, 0.75 ng history, replicate type, exclusion", 49, 56),
    ("2.1 data set: rows per data set", 60, 60),
    ("2.1 data set: FASTAs, design sheet, injected mass", 62, 64),
    ("2.2 shared defaults and the forced mixed-species setting", 77, 77),
    ("2.2 predictions stated before any data", 81, 81),
    ("3 bounded outcome and out of scope", 101, 103),
    ("4.1 inputs, taxon, declared share, FASTA concatenation", 107, 121),
    ("4.3 preparation, truth builder, lifecycle truth, featureKey, inTaxon", 127, 138),
    ("5.1 to 5.6 estimands, runs and data sets, truth table, design, arms, baselines, metrics", 142, 291),
    ("5.8 primary comparisons, margins, three statements, decision rule, expected outcomes, falsification", 297, 346),
    ("5.9 uncertainty: what the data can resolve, formation rule of the run-level interval, secondary data sets", 367, 373),
    ("5.10 multiplicity", 375, 380),
    ("7 reproducibility: inputs, environment, declarations, determinism, replay, provenance, no silent fallbacks", 415, 422),
    ("8 chunks rule", 442, 442),
    ("8.1 steps before the counted run, each with its stop rule", 444, 457),
    ("9 acceptance criteria", 459, 472),
    ("10 tests (definitions of the scoring quantities and the formation rule)", 478, 478),
    ("11 attempts and stop rules (the paragraph also holds budget history)", 501, 501),
    ("15 decisions that are the owner's, answered", 576, 589),
    ("22 revision row VAL-56: the RUV-III-C input record (ruv-input.tsv)", 786, 800),
    ("23 one-directional coverage (VAL-163) and statement B's own regime T2", 802, 830),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md`. Nothing below is applied to the frozen text above; the later resolution of
each item is post-look. Registers and dates are those the ticket gives.

### A. Proposed texts not applied (section 24.3, register `audits/NOTE-validation-readiness-20261125.md`, 2026-11-25)

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| N1 | Legacy test and its predictions after KIT-201 (VAL-127, VAL-131): proposed rewording of 2.2 (DIA row, shared-defaults end) and of the 9.8 % to 10.1 % and 38.5 % to 38.9 % figures in 2.2 and 5.8 (a); binds only after KIT-201 merges | 857 to 861 | auditor | proposed, not applied; the declaration states which text applies at the release commit |
| N2 | F4 rests on the superseded G1D class (VAL-133, VAL-136, VAL-178 (2)): proposed replacement of F4's Pass and Outcomes cells, and the same words in 2.3's F4 row, A1's parenthesis, A2's D19 clause and 14 row 10; changes how F4 is judged | 863; F4 row 451; 2.3 row 90 | auditor | proposed, not applied; F4 as frozen above stands until the auditor rules |
| N3 | Resolution with `se_inflation` (VAL-137, VAL-165 (3)): proposed paragraph after 5.9's resolution table (lambda about 1.38 for P1; no division of the data's SE by lambda) | 865 | auditor | proposed, not applied |
| N4 | VAL-147 (4) on PXD055981: proposed R0 addition (two counts of multi-accession `Protein.Group` keys, one of them with no cache `Entry`, written to `ticket/gates/val147.tsv`; no stop rule; no arm output read) | 867 | owner or coordinator | proposed, not applied; no ticket owns the measurement; `Adding a measurement is not this revision's to make` |
| N5 | KIT-210's remedy before the cut (VAL-152 (7)): proposed sentence for 2.2 and section 22 on which RUV-III-C form the DIA arms run at the release commit; whether the RUV-default ruling stands on KIT-188's zero-filled figures | 869 | owner (the note's Q1) | open; owner's |
| N6 | Section 14 and 5.9 against KIT-159 revision 1.23 (checked as fact, not re-audited) | 871 | auditor | open; section 14 was checked against revision 1.7 only |

### B. Pending gates and facts the ticket records as not yet met (section 24.1, 2026-11-25)

| Item | Lines | State |
|---|---|---|
| Section 23's regime T2 (the coverage generator `tests/test-coverage-k160.R`, its parameters, the share rule and the pass band) | 830 ("to be audited before KIT-160 declares"), 825 to 829 | open audit item; the regime runs before the counted declaration and is never run against this ticket's data |
| KIT-159 acceptance criterion A1 (L1a, L1b, L2, L3; G1 to G6, G8, G10 to G15; G5 for every route; G13 in the bundle jobs; the harness suite re-run after the last product merge) | 838 | open; met only after the last product merge; no lifecycle or counted request before it (register CC3) |
| G14 (c)'s factor f (section 11's figure at f = 4; the counted `--chunks k`) | 838, 442, 499 | unmeasured |
| Release-commit prerequisites: the plan's table (31 tickets marked yes on 2026-11-25, 15 not merged: KIT-190, 198, 200, 201, 202, 204, 212 to 219, 221; KIT-220 pending the owner's SD-5) | 839 | pending |
| The owner's RUV-default ruling reported by KIT-188 (VAL-84 (3), VAL-106 (4)) | 839 | pending, owner's |
| KIT-210's remedy for RUV-III-C's zero-filling, or the release's warning with the limit stated (VAL-152 (7)); no ticket exists yet for either branch | 839, 869 | pending |
| F4's outcome on the DIA_LIMPA lane (KIT-159 G1(a), D19; KIT-184's re-freeze, VAL-178 (2), not merged on 2026-11-25) | 451, 589, 863 | pending: outcomes (i) to (iv) of F4 stay as frozen; D19 is the owner's |
| `release_commit`, `taxon_id` (read by R0 from the committed `action-scripts.md`, 4.1), the UniProt release, the annotated share of human keys and the declared `annotation.min_share` (rounded down to 0.01), `k` of `--chunks` | 117 to 119, 416, 442, 448 | not yet fixed; set in R0, the lifecycle and the counted declaration |
| The yeast share among `p15` keys for the T2 generator (counted from the frozen input by the species rule of 5.3.3 in R0, rounded to 0.01; working figure one third) | 825 | not yet counted |
| Cache over 5 MB: stop for the owner's re-hosting choice (KIT-159 D15) | 117, 448 | contingent |

### C. Owner decisions

The ticket states "Open: none for this ticket" (line 589) and "Owner decisions. None open for this ticket" (line 842), with decisions 1 to 6 answered on 2026-11-23 (lines 578 to 587: VAL-25, VAL-32; the orchestrator's reading of decision 5 is recorded at line 586). The only owner items attached to this ticket are N5 (above), KIT-159's D19 (line 589) and the cache re-hosting choice D15 (line 448).

### D. Open audit findings

The closure tables (sections 17, 18, 21) record every finding of the registers `AUDIT-KIT-160-plan-round2-20261123.md` (2026-11-23) as closed and "Not closable within this ticket: none" (line 784). The items still waiting for an auditor are N1, N2, N3, N6 and section 23's T2 (lines 857, 863, 865, 871, 830).

### E. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. The group labels. 4.3 says "group = mix" and the mixes carry a hyphen (`H1E-E`), while the harness reads a baseline contrast as `<group>-<group>` (KIT-159 `valParseContrasts`). The preparation writes the group as the mix name with the hyphen replaced by an underscore (`H1E_E`), and the contrasts as `H1E_E-H1E_C`. The ticket does not state this.
2. The layout of sheet cells J49:N60. The ticket gives the cell range (lines 135, 173) and the five values per mix of 5.3.1, not which column holds which species or which row which mix. The preparation assumes the column order of 5.3.1 (K562, E. coli, HeLa, yeast, yeast over E. coli) and the mix order of 2.1 (H1E-A to H1E-F, H2E-A, H2E-E, H3E-A, H3E-E, H4E-C, H4E-E; row 55 = H2E-A agrees with "sheet N55 = 0", line 136), and refuses (`val_truth_invalid`) when the five mixes of 5.3.1 do not reproduce to 1e-12. This cannot be checked without the file.
3. The truth table is one table per contrast (the harness's `expected` is one number per key); the table ids are the contrast ids. The ticket does not name them.
4. The human truth for the lifecycle contrasts uses the human amount as K562 plus HeLa over E. coli; the ticket says "from the sheet's human/E. coli ratios" (line 136) and does not give the sum.
5. The sample name of the design is the output of `janitor::make_clean_names` on the run name, the function `sanitizeProtImportRunNames` applies through `sanitizeProtImportTable`; the ticket says to call `sanitizeProtImportRunNames`, which takes a workflow object and not a vector of names.
6. `ultra-lfq-libgen.log.txt` is in `MANIFEST.tsv` for KIT-160 (supporting) but not in 4.1's table; it is not in `inputs.tsv`.
7. The `uniprot_cache` row of 4.1 is built by R0 and has no URL or hash yet; it is not in `inputs.tsv`.
8. The unit ids (`<dataset>-full`, `<dataset>-del<r>`) and the data set id `lc` for the blind lifecycle of 8.1 F5 (the ticket names `p15-full` once, line 418, and `lifecycle_units` without ids, line 453); the primary contrast listed first among the six (5.2 lists them in the order of 5.3.2).
9. The human truth of a lifecycle contrast: (K562 plus HeLa) over E. coli, a human key `null` when its expected value is 0 and `changed` otherwise (4.3, line 136, says only "human from the sheet's human/E. coli ratios").
10. Precedence when a key is both multi-species and holds an accession in no FASTA: `ambiguous` first (5.3.3, line 201, does not say).
11. The plate ordering of the replicate index: by plate number, then row, then column (4.3 step 2, line 131, says "plate then row then column").
12. `annotation.accessions` handed to the harness: the distinct accessions of the whole report, not the `Protein.Group` strings (4.1, line 119, defines `inTaxon` on keys and the share over human accessions).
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
        "# KIT-160 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-160/ticket-snapshot.md`, ticket revision 1.11, "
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
