# KIT-295 outcome (the stage's result note; sections are added as the stage proceeds)

## Process deviations

1. **Predictions committed together with fixes (2026-12-01 to 2026-12-02).** The house rule (`predictions.md` header: predictions amended in their own commit) was not kept for the B and C requests: every prediction was committed before its send, but in commits that also carried runner fixes (1478cc4f, 35d1626e, 48420c7a and d9ddb6ee; the commit named in the coordinator's message, 2812711f, holds the KIT-165 fix and the KIT-166 note, and the B and C predictions are in 1478cc4f, as the lifecycle read 1 and 2 registers correct). No prediction was adjusted after its result. From the third dispatch on, predictions go in their own commit before the send.
2. **The step-P pins were written after the lifecycle sends**, not before (lifecycle read 1, point 7); the lifecycle preparations were unchanged from first run to pin.
3. **KIT-160 hash mismatch routed as a provenance check**, not a stop for the owner (coordinator ruling, recorded in the ledger as VAL-479).

## Counted run, label-free sets: binding, spend and R-14 notes (2026-12-05, backlog O-10)

Source: `AUDIT-KIT-296-299-results-20261204.md` sections 1 (R-11, R-14), 7.1, 7.2 and 7.7. Job minutes were re-read from the GitHub job records of the five runs; nothing else was re-derived.

- **Binding.** The Cox (`cox`) and IonStar (`ion1`) cells of KIT-296 come from re-send 4, run 47262590376, on run commit `1e223c96b` (single parent `9df15aeb5`; three files of `kit-295/` changed: `k295-lib.R`, new `fetch-check.R` and `amendment-fetchfix.md`; a transport fallback for `ftp.pride.ebi.ac.uk` only, declared deviation R-11). Every other set is bound to `9df15aeb5`. The counted r2 run (47175237252) and re-send 1 (47207650076) produced no Cox or IonStar result.
- **Spend.** Three re-sends 105.8 job-minutes (7.05 core-h); counted run plus re-sends 1,472.5 job-minutes = 98.2 core-h; with the fetch-check lifecycle 99.1 core-h; plan 85.78; ceiling 220 (VAL-549). The 1,366.7 job-minutes of the 14 counted runs is the audit's figure and was not re-derived here (unverified). Rows are in `spend.tsv` and `runs.tsv`.
- **R-14 (info), recorded as noted by the audit.**
  - (a) `truth_recall_at_precision` rows carry no truth id in `detail` (only `0.98`, `0.95`). On IonStar the 120 rows are one set per contrast and option; both truths have the same classes, so the value is unambiguous.
  - (b) `truth_calls_outside_reference` includes calls on unchanged features (Cox `none`: 1,521 = 1,504 null calls + 17 calls on features without a unique key), wider than the sentence of declaration 5e ("a call on a marked feature"). It must not be printed as "calls on features without a truth class" on a set that has a null class. Label at reporting.
  - (c) VAL-557 does not state the spend against the ceiling or the VAL-54 conditions; it gives the fetch-check as 112 s (sum of the table's `seconds`), while `scripts.tsv` reads 124 s. This note and the `spend.tsv` rows are the correction.
  - (d) R-09 also applies to run 47262590376: its `exemplar.tsv` names `ion1` for a band `proteomics_label_free`, while KIT-296 declares Cox and IonStar as context ticks of the DIA sub-band with exemplar `p15`. Label at reporting.
  - (e) The re-send's score job scored Cox and IonStar without TMT (TMT was scored alone in run 47175237252); no per-set measure depends on the other sets.
- **Not verified here:** the cause of re-send 3's refusal (taken from VAL-558; job logs not read), the serving scheme of the counted cells (the run exports no download log, VAL-557), and the figures R-14 (a), (b), (d), (e), which are the audit's readings of artifacts not fetched in this edit.
