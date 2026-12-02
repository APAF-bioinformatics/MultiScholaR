# KIT-304: the raw_data_s4 digest in the gui-entry-proteomics prot_dia_limpa lane (from the R2 artefacts, run 46730722404)

Question (coordinator): a help sentence cannot change imported data; which field differs, and why?

Read from `failures-base.txt` and `failures.txt` of the run (lane `KIT-101 entry lane prot_dia_limpa`):
- Base (22 failures): `actual$states$raw_data_s4` differs from the oracle in 21 of them (20 with `actual$states$qvalue_filtered` as well, 1 alone); 1 is `dynamic_qc_tabs`. The raw_data_s4 digest mismatch is therefore **already present on the base** (a stored digest the runner does not reproduce).
- Head (24 failures): the same 22, plus 2 whose only differing field is `actual$outputs$proteomics_workflow-normalization-ruv_covariates_panel`, and one of the 22 also carries that field. So the **only field the head adds is the `ruv_covariates_panel` output**, whose text is the help sentence of `R/mod_prot_norm_observer_helpers.R:92` (commit 1 edited it).
- test-prot-norm-core.R: the same 379 failing expectations on both sides; head differs in the KIT-111 captures of `ruv_covariates_panel` (23 mentions on head, 1 on base).

Finding: the cause of the added difference is the panel text only. The raw_data_s4 difference is pre-existing and not caused by KIT-304. The sentence edit is reverted out of commit 1 (coordinator's ruling); the two files should come back `same`.

## Correction (2026-12-02, implementation audit I-01, AUDIT-KIT-304-impl-20261202)

The attribution above is incomplete for `test-prot-norm-core.R`. The panel sentence was not its only cause: with the proteomics gate on by default,
`omicNormSetRuvDesignResult(..., "proteomics")` stores the panel's "what the last run did" after every proteomics run, so the KIT-111 capture element
`norm_fields` (a digest of every field of the tab's `normData`) gains the field `ruv_design_result` (legacy result digest `7738a40299c7adf3`; legacy
correction `89c275930a5ca01c`). That field was present in R2 and was missed; after the sentence revert (R4) it is the only cause. The finding on
`raw_data_s4` (pre-existing on the base) stands. Moved by design (VAL-491), deferred to the VAL-410 re-record, nothing edited: `test-prot-norm-core.R`
1483/379 to 1495/379 (five message-changed KIT-111 blocks: W1 (a) DIA, W1 (a) DIA_LIMPA, W2 DIA, W2 DIA_LIMPA, W2 (R7); two count-changed W3 blocks, +8 and +4 passed).

## Second correction (2026-12-02, AUDIT-KIT-304-impl Re-check 2, R9)
The first correction above says the panel sentence "was not its only cause" for `test-prot-norm-core.R`. R9 (run 46803519098) shows it was no cause at all: the 23 `ruv_covariates_panel` mentions are all in `test-gui-entry-proteomics.R`, and `test-prot-norm-core.R` never mentions that output (1511/379 on both sides). Its only cause is the `ruv_design_result` field of `norm_fields`. R2's attribution of those mentions to this file belonged to the GUI-entry file.
