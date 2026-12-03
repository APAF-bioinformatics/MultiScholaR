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
    ("1 authority: user statements, ledger rows, owner's answers, registers, omics parity", 23, 29),
    ("2.6 not verified, and how each is handled (outcomes fixed in advance)", 85, 95),
    ("3 bounded outcome, hand-offs and out of scope", 99, 113),
    ("4 data and provenance: inputs (airway row 123), citation stop rule, declared outputs, annotation retrieval", 117, 133),
    ("5.1 the tests offered, rule D5 (i) to (iv), pre-selection", 137, 156),
    ("5.2 definitions and rules, 5.3 identifiers and organisms, 5.4 limits", 158, 183),
    ("6.1 vehicle (the airway arm, the post-cell hook, F3), simulation checks, claim limit", 187, 193),
    ("6.2 estimands and interval", 195, 201),
    ("6.3 checks: gate F5, the common model, V3, V3a, V3c, R, V3s, V4, V1, V2, V5, V5b, V6a, V6b, V7 to V10", 203, 228),
    ("6.4 power and resolution, expected outcome on the high-count class, arithmetic", 230, 240),
    ("6.5 truth, circularity, threats, falsification, blind lifecycle", 242, 252),
    ("7 reproducibility", 254, 263),
    ("8.4 refusals", 374, 376),
    ("8.6 gate, stored references, gate-off evidence", 382, 385),
    ("9 acceptance criteria", 393, 409),
    ("10 tests", 411, 423),
    ("11 verification and experiment budget, stop rules, feasibility gates F1 to F6", 425, 459),
    ("12 deliverables (the airway preparation is named at 464)", 461, 467),
    ("14 needs from KIT-159", 484, 506),
    ("18 decisions that are the user's (D11, open)", 591, 608),
    ("20 owner's answers of 2026-11-23 applied", 638, 659),
    ("22 revision row KIT-203; 23 revision row KIT-205; 24 readiness revision rows; addendum KIT-240", 684, 718),
]

OPEN_CHOICES = r'''
## Choices still open at the freeze

Written by the preparer, not verbatim (KIT-295 7.0 item 2). Line numbers are those of
`ticket-snapshot.md`. Nothing below is applied to the frozen text above; the later resolution of
each item is post-look. Registers and dates are those the ticket gives. This ticket's verdicts
V1, V5 and V6a read the airway shipped arm's DE lists, which the KIT-295 stage computes (legacy
Automatic) before the ticket's own counted run.

### A. Proposed texts not applied, and owner decisions

| Id | Item | Lines | Whose | State |
|---|---|---|---|---|
| D11 | Is a class whose bias the test's own sentence states inside the test's assumptions for rule (i)? Options (a) the rule stands, (b) printed under rule (ii); the auditor recommends (b). It decides no code and is needed before the counted declaration only; the text of 5.1, 5.4, V3a and 6.4 changes with the answer | 591 to 608; 152, 181, 214, 238 | owner (pool X30, X35, X39) | open |
| N1 | Re-check 8 (the kernel seam against `processEnrichments()` and the enrichment tab as KIT-215, KIT-216 and KIT-219 leave them) and re-check 11 (the test-lane line of 24 row 3) | 712 | auditor | open, not applied |
| N2 | Whether the transcriptomics enrichment adopts VAL-170's outcomes ('tested, no term', 'no list', the refusal when no term of testable size exists) for parity with proteomics; changes what this ticket's tests report | 713 | coordinator, then the owner if it is science | open, not applied |
| N3 | KIT-240's integration tile: base and head of the gate-off identity either lie on one side of KIT-240's merge or the tile is listed as the expected difference | 718, 384 | coordinator | open |
| D1 | When the gate opens: after the primary passes in an informative scenario A, the offered tests' V3 and V3a results are known, V5 is not "fail", V8 is identical and KIT-170 has used it; a "not informative" primary returns to the owner | 644 | owner, answered 2026-11-23 | answered; the conditions are met later |

### B. Pending gates and facts the ticket records as not yet met

| Item | Lines | State |
|---|---|---|
| Gate F1 (Wallenius path, `kegga`, `camera`, `fry`, `cameraPR` on the locked edgeR and limma) | 454 | not run |
| Gate F2, including the identifier namespace of the g:Profiler GMT (Ensembl gene, Entrez or symbol), the release-specific link, the electronic-annotation variant, the gene-name variant V9 matches against, and whether `gconvert` gives the GMT's namespace; if no release-specific link, the GO:BP table is committed under `kit-168/` | 455, 173, 123 | not run; the namespace is decided only here. The benchmark `README.md` and `MANIFEST.tsv` say the same ("gate F2 of KIT-168 still decides the identifier namespace"); the downloaded file's name carries `ENSG` and this preparation exports Ensembl gene ids as `GeneName` (V5, line 221), neither of which decides it |
| Gate F3 (the trx DA fit reachable from the post-cell hook outside test mode; `logCPM` carried or `mean_expression` shown to be `logCPM`) | 456, 6.1 at 187 | not run |
| Gate F4 (the airway tarball's member loads with the lock's `SummarizedExperiment`; integer counts exported; exon-union lengths computed; count quantiles and the dispersion trend recorded) | 457 | not run; this ticket's `prepare.R` is its first test |
| Gate F5 (design gate): configurations, 0.15 threshold, scenario A, sigma, the dispersion trend | 205, 458 | not run; scenario A and sigma are written into the counted declaration |
| Gate F6 (`gsea` offline, reproducibility, tie order, the p-value floor, Linux and Windows) | 459 | not run |
| Whether GO:0051384 has 5 to 500 genes in B, and whether it reaches BH 0.05 on airway (four outcomes fixed in advance) | 93, 221 | not known |
| Record-phase checks: each DOI, volume and page of the section 4 table, and the airway licence copied verbatim from the tarball's `DESCRIPTION`; a citation that cannot be confirmed stops the row | 127, 123 | not done |
| Whether the built KIT-159 allow-list admits `statistic` in phase `pre` outputs (F4's trend, F5's mean abs z and sigma); if not, the gates request does not run | 129 | not checked |
| Merge prerequisites in front matter: KIT-215 (implementing), KIT-216 and KIT-219 (pending), KIT-208 (merged); the V8 golden record is taken on a commit that contains KIT-205, KIT-215, KIT-216 and KIT-219 | 706, 707, 698 | pending |
| D10's ceilings (48.3 core-hours at f = 4, 53.3 with a split F5, 84.7 serially) and the test lanes priced in 24 row 3 | 425 to 449, 708 | the measured chunk factor f (KIT-159 G14 (c)) is unmeasured |

### C. Open audit findings

The closure tables (sections 16, 17, 21) record every finding of the registers
`AUDIT-KIT-168-plan-20261123.md`, `AUDIT-KIT-168-plan-closure-20261124.md` and
`AUDIT-KIT-168-plan-round2-20261123.md` as closed ("No finding was left without a change", lines
589 and 682). The items still waiting for an auditor are N1 above (line 712) and the readiness
note's checks of section 24.

### D. Choices the ticket leaves to the preparation (recorded in `prepare.R` comments and `PREP-NOTES.md`)

1. **The tarball member.** Lines 123 and 464 and KIT-295 4.5 name `airway/data/airway.rda`. The
   tarball's tar header (names and sizes only were read) lists `airway/data/airway.RData` (5,651,312
   bytes) and `airway/data/gse.rda` (6,197,323 bytes), and no `airway.rda`. The preparation takes
   `airway/data/airway.RData`, the object `airway`. The ticket's name is a spelling difference of
   the same object, not read, and is not edited in the snapshot.
2. **The input row.** One row, role `airway_data`, the tarball with the member above; the member's
   own SHA-256 and size are computed by the record phase (`members-airway_data.tsv`, not written
   here); the licence text is `MANIFEST.tsv`'s ("LGPL (package DESCRIPTION)"), not the verbatim
   `DESCRIPTION` text; the citation is the ticket's wording with its DOI unconfirmed (line 127);
   the archive URL that KIT-295 3.2 item 4 asks for is not in `MANIFEST.tsv` and is not invented.
3. **Group labels and contrast.** The groups are `dex` (treated) and `untrt`, the contrast
   `dex-untrt`; the ticket says "dexamethasone against untreated" (line 221) and does not name the
   labels. The cell line is a design column `cell` (the paired structure the route does not model,
   stated at line 221).
4. **Sample names** are the SRA run accessions of `colData(airway)$Run`, unchanged.
5. **The exported count table** has `GeneID` and `GeneName`, both the Ensembl gene id, then the
   eight run columns as integers, every gene of the object, no filter (the route's own
   `trxExpressionFilter` filters). The gene length is **not** a column of it: the transcriptomics
   import treats every column other than the id and name columns as a sample. The length goes to
   `gene-lengths.tsv` (`GeneID`, `length`, `length_source = airway_rowRanges_union_exon`), the
   bases in the union of each gene's exons from `rowRanges`.
6. **The truth** (`buildTruth`): two tables, `declared_genes` (the six genes of line 221, found by
   symbol in the object's `rowData`, expected direction up) and `declared_term` (`GO:0051384`, up).
   The ticket does not give the six genes' Ensembl ids; they are read from the object, and the
   preparation refuses when a symbol is not found exactly once. Gene-set membership is not part of
   the airway input row; the term's genes come from the GMT or table of F2 at scoring time.
7. **`featureKey`** is the Ensembl id with a trailing `.<digits>` version removed, `ok` for every
   non-empty id, `unmapped` for an empty or NA id; two different ids that give one key are refused
   when the preparation runs.
8. **Ids**: data set `airway`, unit `airway-full`, replicate = the rank of the sample within its
   group in the object's column order.
9. **Seeds**: none is set by the preparation; the airway verdicts' seed (20261123, V6a) and the
   stage's seed belong to the declarations.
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
        "# KIT-168 frozen rules (KIT-295 step zero, 7.0 item 1)\n\n"
        "Snapshot: `docs/qa/workflow-execution/kit/kit-168/ticket-snapshot.md`, ticket revision 1.10, "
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
