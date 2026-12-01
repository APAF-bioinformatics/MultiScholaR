# Items for the KIT-295 declaration (section 10), recorded from lifecycle read 1 (2026-12-02)

1. **ITSD normalisation off for route `metab_lc`** (KIT-166 G-M6 frozen text: "ITSD refusing with no match: ITSD normalisation off forced for every arm, declared in the counted declaration"). The runner forces `norm-apply_itsd = FALSE`; reason recorded in the input ledger; the trigger (the unclassed `qc_itsd` refusal and `none` refusing at `norm` before the force) is inferred, because the messages were withheld. KIT-298 section 2's "N1 = the shipped default" reads "the shipped default with ITSD normalisation off (G-M6)".
2. **Legacy arms on lipidomics and metabolomics are declared `either`** (an assay may be kept without RUV with a notice); the record carries what was read as `ruv_read_as` and `assay_without_factors`.
3. **Tables are read by the runner** after the state is inspected (an assay the kernel refused carries no uncorrected values: read as `off`, the refusal recorded).
4. **k and rule for proteomics and transcriptomics** come from the app's own RUV records (`best_k`, `ruv_k_rule`, `ruv_k_estimate`, `ruv_applied`; the `trx_ruvs` design record), never from `ruv.tsv` (it holds k only for lipidomics and metabolomics).
5. **Step messages are kept (masked, 300 characters) on every job.**
6. **Download rule:** a fresh, non-resumed download whose SHA-256 differs from the manifest stops after the second attempt.
7. **Sizing:** every request is sized on its route's measured f and A (`spend-estimate-restated.tsv`), with an explicit script `timeout_minutes` of at most 280.
8. **Unmatched supplied controls are named** (`controls-unmatched.tsv`).
9. **Pins:** the step-P pins are `step-p-pins.tsv`, with dated rows for the files changed after 2026-12-01 (KIT-160, KIT-162, KIT-165). Order deviation: the pins were written after the lifecycle sends, not before them; every lifecycle preparation (KIT-161, 165, 166, 168) was unchanged from its first run to its pin.
10. **Console:** the app's console output goes to a private file on every job (LC-10).

## Gate F-S: the ERCC ExFold annotation (lifecycle read 3, point 5; added 2026-12-02)

11. **Retrieval and pin.** Thermo Fisher's ERCC ExFold annotation `cms_095046.txt`, URL `https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt`, retrieved by request FS-2 (run 46679886115) on 2026-12-01 (job log date); SHA-256 `5151b394332477301851404d37b907cb6f27c9aaa2569e288531a839d6ca2b3b`, 4,086 bytes, 92 rows. The counted request fetches it by URL and refuses a file whose SHA-256 differs (the pin also guards a moved or changed file).
12. **Licence finding.** No licence statement was found for the file; one R package's documentation doubts that it is freely redistributable. Used inside the job only (VAL-47); the table is not committed, not uploaded and not redistributed; only the URL, the SHA-256, the size and counts leave the job.
13. **Attribution.** Thermo Fisher Scientific, ERCC ExFold RNA Spike-In Mixes documentation (the annotation file above); External RNA Controls Consortium (ERCC) reference for the 92 spike-in controls.
14. **SEQC control list.** The supplied controls are the ratio-1 subgroup (subgroup B, 23 ERCC ids), identified by the pinned table, intersected with the ERCC ids of the SEQC tables (92) and the expression filter of the route (at least 20 must remain, read from the counted run's pre-RUV state, KIT-295 4.6). The list is recorded by its SHA-256 and the rule, per site; naming the standard ERCC ids publishes a fact, not the table. Gate F-S request FS-2: 23 of 23 ratio-1 ids present in SEQC.

## Counted-request guard and bound commit (lifecycle read 3)

15. **Guard.** In every counted request the first completed RUV cell whose k cannot be read stops the request at once (`k295KFound`, `k295GuardStop`; sentinel `guard-stop.txt`, checked at the start of every cell and recorded in `checks.tsv`).
16. **Bound commit.** The counted runs bind to the staging head after the KIT-285 and KIT-286 merges, named in the declaration; the DIA and limpa lifecycles run as new items on it; the diff check (`diff-check.py`, `route-map.tsv`) lists the files changed between each observed lifecycle's package commit and that head, mapped to routes, and only routes with changed files are re-observed.
