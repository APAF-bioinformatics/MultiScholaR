# KIT-309 repair round predictions (AUDIT-KIT-309 A-01, A-05, A-04, A-09), committed before the run

Change: `acceptWorkflowOmicsDaManifest` copies each assay's `ruv_df_adjustment` (from the first comparison holding it) into the manifest's model, so the analysis record carries it; T1 gains the record expectation and a second comparison; NEWS rewording; a stale comment. Base: 1baf4311 (staging + the previous new file). Ceiling 6 core-hours.

- test-kit309-lipid-metab-app-route.R: head all pass; base fails by value in T1 (record and second comparison), T2 to T8 as before.
- test-workflow-analysis-record, test-workflow-omics-da-contrasts, test-kit201-treat-moderation: `same` (no run without a record has `ruv_df_adjustment`; the manifest model is unchanged for them).
