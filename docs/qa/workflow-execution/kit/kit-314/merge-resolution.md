# KIT-314: merge resolutions (F9: origin/kit-313 0fc70f99 into 9ccd452a2 = 37c9d98fc; staging b51b7ba1 = 4f887fcca)

The per-file resolutions, with the hunk counts and what each file keeps of both sides, are the table in section (1) of Addendum 3 of
`tickets/kit/audits/AUDIT-KIT-314-impl-20261205.md` ("Merge resolutions against both sides' intent"). Seven R files were resolved by
keeping both sides: `func_omics_ruv_factors.R`, `func_prot_norm_optimization_helpers.R`, `utils_omic_gui_config.R`,
`utils_workflow_analysis_record.R`, `utils_workflow_dia_products.R` (one `fixed` per operation), `utils_workflow_omics_declarations.R`
(the value object is `result_value`), `utils_workflow_operations.R` and `utils_workflow_trx_declarations.R`. The staging merge
(4f887fcca) conflicted nowhere. The audit found one defect that the merge exposed but did not cause (N-10, repaired in the commit
that follows this note).
