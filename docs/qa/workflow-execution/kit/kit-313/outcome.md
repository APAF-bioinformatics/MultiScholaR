# KIT-313 code half: current decision record (implementer, 2026-12-05)

**State.** Sections 3, 4 and 6 are implemented on branch kit-313, with the G1 rule of VAL-592 and the repairs of the implementation audit
(`tickets/kit/audits/AUDIT-KIT-313-impl-20261205.md`, NOT READY at e6e1cbad). Code head under test: 5f0e3534 (repairs F1-F6); the run table
is `runs.tsv`, the spend `spend.tsv` (139.8 core-h to the e6e1cbad runs, every run by job minutes of all non-skipped jobs x 4 / 60).
Sections 5 (validation) and 3.6 (figures) are not done here. KIT-312 and KIT-315 are merged; the KIT-314 merge is not mine.

**G1 (VAL-592).**
- Earlier rule (a record without the first-pass markers): no check runs, none of the check's or the variant's fields is recorded, and no
  NULL-valued name is added to any product (limpa `ruv_result`, omics saved product, trx grid product).
- Current rule: the check's bounds and domains are fixed into the step's record; the replay reads them
  (`MultiScholaR.ruv_first_pass_recorded_check`, set by `workflowReplayRuleOptions`) and never the live limits table. A current-rule
  first-pass step without recorded bounds, or an assay missing from the per-assay bounds, is refused at replay with the classed error
  `ruv_first_pass_recorded_bounds_missing`.

**Audit repairs (this pass).** F1 limpa `ruv_first_pass` no longer a NULL name; F2 omics share and floor only where the share exists; F3 the
classic/DIA and trx T6b tests plant the bound after the record and assert the absence of the fields, plus a limpa T6b; F4 the classed error
above and its unit test; F5 T5 for all four routes and T3 named in the A to B tests (D2 in predictions.md); F6 comments, NEWS and the
unreachable "earlier" variant removed (`ruvFirstPassRecordFields` always writes the least-changed variant); F7 records reconciled.
F8 (prot-norm-core captures: stale on base, marker rows only on head) belongs to the VAL-410 re-record; F9 (KIT-314 merge) is not mine.

**Deviations.** D1 (T6b is an emulation, limpa included) and D2 (T1 split, T3 by the A to B tests): `predictions.md`.

**Open.** Read the two repaired-head runs (new files fail-first against e6e1cbad plus the test files, dependents and R CMD check against
53ab6227, both with `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`); the implementation audit re-read; 3.6 figures after the validation run; public harness
changes; public group counts for P10; proteomics and transcriptomics replay journeys; the owner's wording (the "Share of the features kept as
controls" label and the NEWS sentence).

## Ledger rows
VAL-592 (staging) is the G1 row; the earlier drafts for the share and floor, the joint statistic and the diagnostic contrast are unchanged
(numbers blank): the first-pass share and floor are declared parameters of a first-pass variant of each RUV declaration; the statistic is the
first canonical correlation of the centred W with the centred group indicators, the limits table is empty in this code, and outside the domain
a warning only, against the 95th percentile of 2,000 fixed-seed random-subspace draws; the diagnostic "primary contrast" is the difference of
the first two groups in sorted order.
