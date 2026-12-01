KIT-301 step 1 (committed before step 4): classification of the 141 test files that name the RUV-III-C entry points,
by reading (no R). step1-classification.tsv: file, reaches_real_call, fill_needed_at_call, compares, predicted_kind, evidence.
Produced by a delegated reader (sonnet) and spot-checked by the implementer; the step-4 base-versus-head differences
must equal the non-"none" rows (and classify-at-run rows are decided by the run).
Corrections to the ticket's table 5(d): test-kit255 is "none" (its RUV states use complete data, its stored record has no
RUV step); test-kit224 stays "must not move"; three further files are classify-at-run (prot-ruv-factors-in-model,
kit172-downstream, kit254-omics-correlation-skip) and one to watch (workflow-omics-residency).
