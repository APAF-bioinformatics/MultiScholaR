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
