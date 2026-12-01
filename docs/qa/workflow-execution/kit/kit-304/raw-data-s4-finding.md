# KIT-304: the raw_data_s4 digest in the gui-entry-proteomics prot_dia_limpa lane (from the R2 artefacts, run 46730722404)

Question (coordinator): a help sentence cannot change imported data; which field differs, and why?

Read from `failures-base.txt` and `failures.txt` of the run (lane `KIT-101 entry lane prot_dia_limpa`):
- Base (22 failures): `actual$states$raw_data_s4` differs from the oracle in 21 of them (20 with `actual$states$qvalue_filtered` as well, 1 alone); 1 is `dynamic_qc_tabs`. The raw_data_s4 digest mismatch is therefore **already present on the base** (a stored digest the runner does not reproduce).
- Head (24 failures): the same 22, plus 2 whose only differing field is `actual$outputs$proteomics_workflow-normalization-ruv_covariates_panel`, and one of the 22 also carries that field. So the **only field the head adds is the `ruv_covariates_panel` output**, whose text is the help sentence of `R/mod_prot_norm_observer_helpers.R:92` (commit 1 edited it).
- test-prot-norm-core.R: the same 379 failing expectations on both sides; head differs in the KIT-111 captures of `ruv_covariates_panel` (23 mentions on head, 1 on base).

Finding: the cause of the added difference is the panel text only. The raw_data_s4 difference is pre-existing and not caused by KIT-304. The sentence edit is reverted out of commit 1 (coordinator's ruling); the two files should come back `same`.
