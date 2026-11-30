# KIT-286 proof series: predictions, committed before any request

Purpose: the INSTRUMENT only (`driver.R series=proof`, run-tests script). It states no size and no performance claim.
Bindings: head = the commit that carries this file; store recipes in `driver.R` (P0: 8 runs, 140 groups, 4 peptides, plain,
fasta=1; P0r: 8 runs, 40,001 groups, 1 peptide, plain); the generator's seed 283000; fastduckdb at the pin of the tree
(staging a3c31a3c); runner ubuntu-22.04, reference BLAS, R 4.6.1; the proof runs on the tree as it is (before KIT-285
merges: it states no size, K286-34).
Budget: expected 55 job-minutes (3.7 core-hours); ceiling 90 job-minutes (6.0 core-hours); above it stop. Attempts: at
most three instrument re-sends (VAL-54); a defect of the product found by the proof = stop and report, no re-send.
Decision: "instrument proven" only if EVERY row below holds. A row that does not hold is an instrument defect (fixed and
re-sent under VAL-54, with the defect named) or a product defect (stop); the report says which and why.

"Caught" means: the planted fault is recorded with the status, class and text below, the chain stops there, the head
entity is unchanged (`head_unchanged` TRUE), and no later step has a row.

| # | row (driver) | status | last step reached | condition class and text | other observables |
|---|---|---|---|---|---|
| 1 | plant_heap (measure.R, 1 GiB in R's heap) | completed | n/a | none | peak above baseline in [0.9, 1.5] GiB; R heap peak above baseline above 900 MiB; planted_bytes 1,073,741,824 |
| 2 | plant_extern (1 GiB in DuckDB) | completed | n/a | none | peak above baseline in [0.9, 1.6] GiB; R heap peak above baseline below 100 MiB; cgroup reading present when the scope probe says per-run scope works, else reason "shared job cgroup" |
| 3 | chain P0 DIA inprocess, plant=failure | failed | step 1, peptide_qvalue_filter | an unclassed validator error (class not saved_entity_limit, not dia_limit_*), text about unknown parameters | `param_error` TRUE; head_unchanged; attribution unattributed; no step 2 |
| 4 | chain P0 DIA managed, plant=failure | failed | step 1 | same as 3 (the validator refuses in runWorkflowAction before any worker starts) | same |
| 5 | chain P0r DIA inprocess | refused | step 1, peptide_qvalue_filter | class dia_limit_entries > saved_entity_limit; "The DIA-NN report has more than 40,000 different entries in its Protein.Ids column; this version of MultiScholaR handles DIA data with at most 40,000. Nothing from this step was saved." | head_unchanged; attribution protein_or_run; no step 2; store growth by the step 0 entity files that are products (the refusal is raised inside the stream) |
| 6 | chain P0r DIA managed | refused (by text) | step 1 | condition managed_status worker_failed; the same sentence as 5 (class does not travel) | head_unchanged; attribution protein_or_run |
| 7 | chain P0 DIA inprocess, whole chain | completed at every step | da_stage (15 steps) | none | `state_name` equals `state_name_expected` at every step with an expectation; `finish_mock_called` TRUE at every step; `output_files` greater than 0 after the steps that publish figures; `table_observed` TRUE at every step with a table (all but correlation selection's pairs, da_stage); counts_sha256 non-NA at the peptide steps that carry counts; worker_value_max_element_bytes below 8,388,608 everywhere; the accession cleanups apply (fasta table found) |
| 8 | chain P0 DIA managed, whole chain | completed at every step | da_stage | none | as 7 except `finish_mock_called` NA (no mock on the managed launch); IQ (protein_iq_rollup) completed; the managed handoff files exist |
| 9 | chain P0 DIA_LIMPA inprocess | completed at every step | da_stage (9 steps) | none | state names as 7; the DPC step completed; da_stage accepts the correlation-filtered source |
| 10 | chain P0 DIA_LIMPA managed | completed at every step | da_stage | none | as 8 |
| 11 | rollup P0, both routes | completed | n/a | none | page hashes of reference and native equal (`identical_to_partner` TRUE); counts_sha256 equal on both |

Values I do not predict (recorded, not judged in the proof): seconds, peaks of the chains, cgroup figures. The per-step
seconds of rows 7 and 9 are the first timing of a fresh-process chain and feed the budget of J0 to J3.

Known unestablished points that may fail rows 7 to 10 as INSTRUMENT defects: the parameters of normalization-ruv
(norm_method cyclicloess, ruv_mode skip, grouping group) and of the contrast (formula "~ 0 + group", contrast
"grouptreated-groupcontrol"); that a DIA step commits with no completion context; that dpcDE accepts the
correlation-filtered state as its DA source on DIA with limpa (the GUI runs a covariates step first); that the managed
launch publishes with only the project folders of `chainPaths`. A failure there stops that chain and is named.
