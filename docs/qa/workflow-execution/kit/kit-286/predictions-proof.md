# KIT-286 proof series: predictions (r1.4), committed before any request

Purpose: the INSTRUMENT only (`driver.R series=proof`, run-tests script). It states no size and no performance claim.
Bindings: head = the commit that carries this file; store recipes in `driver.R` (P0: 8 runs, 140 groups, 4 peptides, plain,
fasta table; P0d: P0 with one precursor row duplicated; P0e: 8 runs, 140 groups, 1 peptide, Protein.Ids entries of 40,000
characters; P0r: 8 runs, 40,001 groups, 1 peptide); the generator's seed 283000; the fastduckdb pin of the tree; runner
ubuntu-22.04, reference BLAS, R 4.6.1. The proof runs on the tree as it is (before KIT-285 merges: it states no size).
Budget (recorded by the coordinator before any timing of the series exists, dispatch log 2026-11-30): expected 80 job-minutes (5.3 core-hours); ceiling 120 job-minutes (8.0 core-hours) PER SEND; total cap 16 core-hours for the proof. The size series J0 to J4 has its own ceiling, 700 job-minutes (46.7 core-hours), not started by this request. Attempts: at most three instrument re-sends (VAL-54);
a product defect found = stop and report, no re-send. Decision: "instrument proven" only if EVERY row holds. A row that does
not hold is an instrument defect (named; fixed and re-sent) or a product defect (stop); the report says which.

"Caught" = the planted fault is recorded with the status, attribution and text below, the chain stops there, `head_unchanged`
is TRUE (the head entity before and after the stopping step), and no later step has a row.

Texts (exact, N = 40,000):
- ENTRIES: "The DIA-NN report has more than 40,000 different entries in its Protein.Ids column; this version of MultiScholaR handles DIA data with at most 40,000. Nothing from this step was saved."
- Classification of a worker-side refusal is BY TEXT on both launches (class `kit286_step_status`; the class does not travel),
  anchored at both ends (one of the four openings of abortDIASizeLimit's sentences and the exact closing sentence).

| # | row | status | stops at | condition / attribution | other observables |
|---|---|---|---|---|---|
| 1 | plant_heap (1 GiB, R heap) | completed | n/a | none | peak above baseline in [0.9, 1.5] GiB; R heap peak above baseline above 900 MiB; planted_bytes 1,073,741,824 |
| 2 | plant_extern (1 GiB, DuckDB) | completed | n/a | none | peak above baseline in [0.9, 1.6] GiB; R heap peak below 100 MiB; the cgroup reading present when the scope probe says per-run scope works |
| 3 | P0 DIA inprocess, plant=failure | failed | step 1 (Q-value) | text "Q-value parameters required or unknown parameter supplied"; `param_error` TRUE; attribution unattributed; the validator runs inside the worker, so this proves the worker-side plain-failure path in process | head_unchanged TRUE; no step 2 |
| 4 | P0 DIA managed, plant=failure | failed | step 1 | same text; raised by runWorkflowAction in the CONTROLLER before any worker starts: proves the controller path only | head_unchanged TRUE |
| 5 | P0d DIA inprocess | failed | step 3 (precursor_rollup), steps 1 and 2 completed | the worker's text contains "duplicate precursor identities"; NOT a refusal (status failed, attribution unattributed); proves a worker-side plain failure that the text classifier must not call a refusal | head_unchanged TRUE (at the rollup) |
| 6 | P0d DIA managed | failed | step 3 | managed_status worker_failed; the same text; not a refusal | head_unchanged TRUE |
| 7 | P0e DIA inprocess | failed | step 1 (Q-value) | the worker's own text "execution handoff must be bounded immutable metadata"; attribution `worker_envelope` (the value of about 11 MB is above 8,388,608 bytes) | head_unchanged TRUE; no handoff file |
| 8 | P0e DIA managed | failed | step 1 | worker_failed; the worker log holds the same text; attribution `worker_envelope` | head_unchanged TRUE |
| 9 | P0r DIA inprocess | refused (by text) | step 1 (Q-value) | class kit286_step_status; the ENTRIES sentence in full; attribution protein_or_run | head_unchanged TRUE; no step 2 |
| 10 | P0r DIA managed | refused (by text) | step 1 | managed_status worker_failed; the ENTRIES sentence in full; attribution protein_or_run | head_unchanged TRUE |
| 11 | P0 DIA inprocess, skip RUV | completed | da_stage (15 steps) | none | per-step lists below |
| 12 | P0 DIA managed, skip RUV | completed | da_stage | none | per-step lists below; `finish_mock_called` NA |
| 13 | P0 DIA_LIMPA inprocess | completed | da_stage (9 steps) | none | per-step lists below |
| 14 | P0 DIA_LIMPA managed | completed | da_stage | none | per-step lists below |
| 15 | P0 DIA inprocess, DEFAULT RUV (automatic) and publish_da = 1 | completed | da_stage | none | normalization-ruv state `ruv_corrected` (`state_ok`); da_stage `output_files_new` > 0 (result files and figures under results/proteomics/da_proteins); a new entity file for the volcano display |
| 16 | P0 DIA_LIMPA inprocess, DEFAULT RUV (covariates step) and publish_da = 1 | completed | da_stage | none | step `protein_ruv_covariates` state `ruv_covariates`; da_stage accepts that source (R/utils_workflow_dia_da.R:47) and publishes |
| 17 | rollup P0, both routes | completed | n/a | none | page hashes of reference and native equal (`identical_to_partner` TRUE); counts_sha256 equal |

Rows 15 and 16 are two rows (one per route) of the "one small row" the ruling asks for: the default-RUV and publish paths
of each route must be parsed and proven before the series.

## Per-step lists for rows 11 to 16 (every cell can fail; a FALSE in `*_ok` is a failed prediction)

- **State name** (`state_ok`; expected from `GUI_STATE_TABLE`, written from the GUI code with path:line, not from the chain's
  own context): every step with an entry in the table, the normalization in skip mode `normalized`
  (R/mod_prot_norm_workflow_helpers.R:792), the default RUV `ruv_corrected`; da_stage has none.
- **Has a table** (`table_ok`; `table_observed` TRUE): peptide_qvalue_filter, peptide_protein_evidence_filter,
  precursor_rollup, peptide_intensity_filter, minimum_peptides_per_sample, peptide_replicate_filter, peptide_imputation,
  peptide_log2_matrix, peptide_accession_cleanup. NOT predicted: any protein-level step, normalization, correlation, DA.
- **Carries counts** (`counts_ok`; counts_sha256 non-NA): peptide_qvalue_filter, peptide_protein_evidence_filter,
  precursor_rollup, peptide_intensity_filter, minimum_peptides_per_sample, peptide_replicate_filter, peptide_imputation.
- **Publishes figures** (`publish_ok`; `output_files_new` > 0 at THAT step, not cumulative): the seven peptide steps above,
  protein_iq_rollup, protein_accession_cleanup, protein_intensity_filter, protein_duplicate_removal,
  protein_replicate_filter, normalization-ruv, correlation, peptide_log2_matrix, peptide_accession_cleanup,
  protein_dpc_quant, protein_between_sample_normalisation, protein_peptide_count_filter, protein_ruv_covariates; da_stage only
  with publish_da = 1.
- **The accession cleanups really applied** (`cleanup_applied` TRUE, read from the committed state's configuration): the
  peptide_accession_cleanup (DIA_LIMPA) and protein_accession_cleanup (DIA) steps, on both launches, with the synthetic FASTA
  table. FALSE means the step recorded a skip: the fasta table was not found.
- `finish_mock_called` TRUE at every in-process step; worker value elements below 8,388,608 everywhere in rows 11 to 16.

Values I do not predict (recorded, not judged): seconds, peaks, cgroup figures (the first timing of fresh-process chains with
the default RUV and the published DA feeds the budget).

Known unestablished points that may fail rows 11 to 16 as INSTRUMENT defects: the automatic RUV on 8 runs and 140 proteins
may refuse for lack of data (then the default-RUV rows say so and the series uses the larger stores only); the
`publish = TRUE` DA path needs state the tab sets (`completeDIADaDisplay`); the managed launch's publication folders; the
parameters of normalization-ruv and the contrast; that a DIA step commits with no completion context. A failure there
stops that chain and is named.

## Amendment, send 2 of at most 4 (after send 1, run 46391143303; budget used 3.7 min of script time, about 0.9 core-hours of jobs)

Send 1 as observed: rows 1, 2 (plants: 1.002 and 1.281 GiB above baseline, R heap +1029 and +87 MiB, own scope), 3, 4 (the
validator plant, both launches: failed at step 1, text as predicted, `param_error` TRUE, head unchanged, attribution
unattributed) and 17 (the rollup pair identical, counts equal) held. Every other chain stopped at step 1 with the worker's
error "Must use existing variables. `Run` not found in `.data`" (state still `input`, head unchanged): the Q-value step,
with no location. Classified as an INSTRUMENT question until located (no product result judged: no chain reached a second
step). The only change of send 2: the in-process step records the frames where the first worker error is signalled
(`worker_trace`, diagnostic). Predictions unchanged; if the trace shows the product refuses a store of this kind for a
reason that is the product's, the report stops there (no fix).

## Amendment, send 3 of at most 4 (after send 2, run 46394078529)

Send 2 repeated send 1's observations (rows 1 to 4 and 17 as predicted; every other chain stopped at step 1 with the same
"`Run` not found in `.data`"). The calling handler saw only the worker's re-raised error, not the first one, because the
worker's own tryCatch handles it first. Change of send 3 (diagnostic only, instrument): on a failed in-process step the
compute half is re-run in the stepping process under a calling handler and its frames are recorded (`worker_trace`). Nothing
is committed by that re-run. Predictions unchanged; the cause is still unattributed (no product result judged).

## Amendment, send 4 (the last re-send; after DIAG-KIT-286-qvalue-prototype-20261130: INSTRUMENT)

Sends 1 to 3 (runs 46391143303, 46394078529, 46396705218): rows 1 to 4 and 17 held; rows 5 to 16 stopped at step 1 because the
generator's object has no `srlQvalueProteotypicPeptideClean` section in `args` (the app always has it, from the shipped
config), so the Q-value kernel fell back to a default column list without `Run`
(R/func_prot_qc_peptide_methods.R:726). Fix of send 4: the generator builds `args` from the shipped configuration (its own
commit, after this one).
Prediction now: step 1 (the Q-value step) completes in every chain except those whose planted fault is AT step 1 (rows 3 and 4,
the validator plant; rows 7 to 10, P0e envelope and P0r refusal, which stop at step 1 as predicted above). Rows 5 and 6 (P0d)
complete steps 1 and 2 and stop at step 3 (the rollup). Every other row is as predicted above. Rows already read (1 to 4, 17) are
not re-judged. Stop rule unchanged: a stop at any later step is read against the predictions; the product at fault = a RESULT,
stop and hand back; an instrument fault = hand back with the diagnosis, no further send by me.
Budget: ceiling 8.0 core-hours for this send; programme cap 16, 3.1 used before it.

## Amendment, send 5 (re-send 4 of the VAL-54 count; after send 4, run 46401087092)

Send 4 as read (rows 1 to 10 and 17 stand, not re-run; row 8, the managed P0e attribution, is an unpredicted verdict handled
separately and is NOT re-sent): the Q-value step completed in every chain; DIA chains stopped at step 9
(protein_accession_cleanup: the FASTA table has no `database_id`, R/utils_workflow_prot_declarations.R:165) and DIA_LIMPA
chains at step 4 (peptide_accession_cleanup: no `annotation_score`, R/func_prot_annotation_accession_ranking_helpers.R:115).
Instrument fault: the synthetic FASTA table's shape. Fix (own commit): the table gets the GUI table's columns.
Counts at `peptide_replicate_filter` (3 chains of send 4 recorded none; my list predicted them): read in code, by design. The
peptide-group kernel builds the counts accumulator only when the step changes the table
(R/utils_workflow_dia_qc_rollup.R:620-633); when the changes are an identity it reuses the source reference and `next`s with
counts NULL (:620-623). On P0 the replicate filter removes nothing, so no counts. The prediction is amended: counts are
predicted at peptide_qvalue_filter, precursor_rollup, minimum_peptides_per_sample, and at peptide_protein_evidence_filter,
peptide_intensity_filter and peptide_imputation (they recorded counts in send 4); NOT at peptide_replicate_filter on P0.
Rows 11 to 16 (this send runs only these six P0 chains, series `proof-rest`): steps already passed in send 4 pass again
(same lists); past the accession cleanups every chain is now expected to reach `da_stage` (DIA: 15 steps; DIA_LIMPA: 9 steps;
default-RUV rows: DIA normalization-ruv `ruv_corrected`, DIA_LIMPA `protein_ruv_covariates` `ruv_covariates` before the DA),
with `cleanup_applied` TRUE at both accession cleanups and, in rows 15 and 16, `output_files_new` > 0 at the DA stage (published).
Possible instrument faults that remain named: the automatic RUV refusing for lack of data on 8 runs; the publish = TRUE DA's
tab state; parameters of normalization-ruv and the contrast. A stop at a later step is read against the predictions: the
product at fault = a RESULT, stop and hand back; an instrument fault = hand back with the diagnosis, no further send by me.
Budget: ceiling 8.0 core-hours for this send; cap 16, about 5.0 used.

## Amendment, send 6 (written before the fix commit; NOT yet sent; the KIT-286 auditor reads the fix first)

Send 5 (run 46405883142) as read: the FASTA fix held (`cleanup_applied` TRUE at both cleanups, both launches); DIA chains
completed 12 steps and stopped at `normalization-ruv` (parameter list incomplete), DIA_LIMPA chains completed 7 steps and
stopped at `correlation` (in process: the controller's acceptance of the product-only pairs; managed: "another heavy action
is active"). All three were found by the full read of the remaining chain against the GUI (table in the hand-back); fixes in
one commit: the ten declared normalization fields (NULL where unused), the correlation composite as the GUI sequences it
(source read once, pairs then selection on that source, the pairs reservation finished "delivered" before the selection
starts), the in-process finish mock as the test helper's (status returned) and the acceptance receipt checked.
Predictions for send 6 (rows 11 to 16 and row 8; rows 1 to 7, 9, 10 and 17 stand as read, not re-run):
- Rows 11 and 12 (DIA, skip RUV, in process and managed): 15 steps complete, `da_stage` last; `normalization-ruv` commits
  `normalized`; the correlation filter commits `correlation_filtered`; `da_stage` completes (publish_da = 0).
- Rows 13 and 14 (DIA_LIMPA, skip RUV, both launches): 9 steps complete, `da_stage` last, correlation `correlation_filtered`.
- Row 15 (DIA, default RUV, publish_da = 1): `normalization-ruv` automatic commits `ruv_corrected` (it may refuse for lack of data
  on 8 runs and 140 proteins: then the store is enlarged for rows 15 and 16 only, an instrument matter); `da_stage` publishes
  (`output_files_new` > 0, a new entity file for the volcano display).
- Row 16 (DIA_LIMPA, default RUV, publish_da = 1): `protein_ruv_covariates` is NOT in the chain as sent in this series for
  DIA_LIMPA unless `ruv = default`; with it, the state `ruv_covariates` follows the correlation filter and `da_stage` publishes.
- Row 8 (P0e managed): failed at step 1, attribution `worker_envelope`, the envelope text found in the worker log
  `<application root>/worker-<unit>.log`, which is copied beside the step's record and uploaded (`*.worker-*.log`).
- If the managed correlation again meets "another heavy action is active" with the pairs reservation finished, that is a PRODUCT
  finding (the GUI does the same sequence): stop and hand back. Any other later stop: read against these predictions; the
  product at fault = a RESULT; an instrument fault = hand back with the diagnosis.
Budget for send 6: ceiling 8.0 core-hours; cap 16, about 6.8 used.

## Amendment, send 6 as dispatched (after AUDIT-KIT-286-impl section 8; written before the fix commit)

K286-43: the DIA_LIMPA rows ran on a DIA-typed owner; the generator gets `type=DIA_LIMPA` (the type set before the first save, as
tests/testthat/test-kit276-ruv-superseded.R:62-64 does), a store P0L serves rows 13, 14 and 16, and every step record carries
`workflow_type`. Predicted: `workflow_type` is DIA_LIMPA at every step of rows 13, 14 and 16 and DIA at every step of rows 11, 12
and 15 (`type_ok`). K286-44: the clause "a new entity file for the volcano display" of row 15 is DROPPED (not distinguishable in the
record); row 15 and 16 predict `output_files_new` > 0 at the DA stage only. K286-45: the DA's own gate is `diaDaRequest`
(a saved reference, R/utils_workflow_dia_da.R:640-641; the citation of :47 in earlier text was wrong); the reservation finish
is R/utils_workflow_execution.R:901-907; `k276W2Mocks` is tests/testthat/test-kit276-ruv-superseded.R:86-90.
Send 6 is dispatched once, with every row to be read: rows 8, 11 to 16 (the six P0 chains and the P0e managed chain). Ceiling
8.0 core-hours; cap 16, about 6.8 used. The stop rule is unchanged: product at fault = a RESULT, hand back; an instrument fault =
hand back with the diagnosis, no further send by me.

## Amendment, send 7 (prepared, NOT sent; written before the fix commit; after send 6, run 46412291548)

Send 6 as read: rows 8 and 14 hold and stand (not re-run). Rows 11, 12 and 15 ran on an LFQ-typed owner (the generator never typed
a DIA store; `workflow_type` recorded "LFQ"): no valid result, re-run as instrument. Fix: `setWorkflowType("DIA")` before the
first save for `type=DIA`. Prediction error corrected: `normalization-ruv` and `correlation` publish no figures at the step itself
(`output_files_new` 0 in send 6, in process and managed): the GUI publishes those figures through separate figures actions
that run after the step (normalization: `figures` at R/mod_prot_norm_workflow_helpers.R:806-812 with `protNormFiguresActions` and
the composite; correlation: `figures` at :926, the `final_pca` action), so they leave the publish list.
Send 7 (series `proof-send7`, held until the auditor rules on the in-process correlation "stale"): rows 11, 12 and 15 on a DIA-typed
owner, plus two managed rows with the default RUV and the DA published (DIA, DIA_LIMPA), which reach the DA on the launch that
works. Predicted: `workflow_type` DIA at every step of the DIA rows, DIA_LIMPA of the limpa row (`type_ok`). Row 12 (managed):
15 steps through `da_stage`, as in send 6. Rows 11 and 15 (in process): they reach the correlation filter; if the auditor's ruling
changes the in-process composite they are predicted through `da_stage`, otherwise they stop at the correlation filter exactly as in
send 6 (a known instrument matter, not re-judged). The managed default-RUV rows: `normalization-ruv` automatic commits
`ruv_corrected` (DIA), the covariates step commits `ruv_covariates` (DIA_LIMPA), and `da_stage` with publish = TRUE writes result
files and figures (`output_files_new` > 0 at `da_stage`). Product at fault = a RESULT, hand back.

## Amendment, send 7 as dispatched (after AUDIT-KIT-286-impl section 9; written before the K286-46 fix commit)

Ruling: the in-process "stale" is not a product finding (an unmanaged session never goes through a worker request or acceptance). On
the in-process launch the correlation step now calls the app's own entry, `runDIAReferenceCorrelation(workflow, norm, paths, 0.5,
FALSE, "proteomics", "kit286", function() "group", function() list(color_var = "group", shape_var = NULL))`, as
tests/testthat/test-kit276-ruv-superseded.R:147-149 does, with `norm$ruv_normalized_obj` (DIA) or `norm$normalization_input_reference`
(DIA_LIMPA) set to the head. That step is recorded as `extra$inprocess_entry` TRUE and has no worker value size. The managed launch
keeps the worker composite. The in-process launch also records the head entity id around each worker dispatch (diagnostic, does not
gate). `expected_head` is not re-read after the worker.
Send 7 rows: 11 (DIA in process, skip RUV), 12 (DIA managed, skip RUV), 13 (DIA_LIMPA in process, skip RUV), 15 (DIA in process,
default RUV, publish_da = 1), two managed rows with the default RUV and the DA published (DIA, DIA_LIMPA), and 16 (DIA_LIMPA in
process, default RUV, publish_da = 1). Rows 8 and 14 stand (not re-run). Predictions:
- `workflow_type` DIA at every step of the DIA rows, DIA_LIMPA at every step of the limpa rows (`type_ok`).
- Rows 11 and 13: every step completes through `da_stage`; the in-process correlation commits `correlation_filtered`, with
  `output_files_new` possibly above 0 (the entry publishes its table and figures) and no worker value size.
- Row 12 (managed): 15 steps through `da_stage`, as in send 6.
- Row 15: `normalization-ruv` automatic commits `ruv_corrected` (it completed in send 6 on an LFQ-typed owner; re-observed here);
  the correlation filter completes; `da_stage` publishes (`output_files_new` > 0 at `da_stage`).
- Row 16: after the correlation filter, `protein_ruv_covariates` commits `ruv_covariates`; `da_stage` publishes (`output_files_new` > 0).
- The managed default-RUV rows: as rows 15 and 16 with the worker correlation composite.
Product fault at any step = a RESULT: hand back. An instrument fault: hand back with the diagnosis, no further send by me.
Budget: ceiling 7.6 core-hours; cap 16, about 8.4 used.

## Amendment, send 8 (K286-49, K286-50; written before the code changes; after the merges of staging 12f6b865 and kit-285 58780472)

Tree: kit-286 a5e2524e8 = the K286-48 order (staging 12f6b865, which holds KIT-279 and KIT-290, merged, then origin/kit-285 merged,
no conflicts in R or src; NEWS and ledger kept both sides). Rows 1 to 6, 9, 10 and 17 stand as read (their paths are not changed
by KIT-279 or KIT-290 by reading). This send: rows 7, 8 and 11 to 16, on that tree, parse gate first. Ceiling 4.0 core-hours (cap
16, about 10.9 used). A product fault is a RESULT: hand back; an instrument fault: hand back with the diagnosis, no further send.
Rows 7 and 8 rewritten for KIT-290 (the worker's oversize abort is caught: a small failed handoff is written with the same technical
text, then the worker stops; `job$error` keeps the raw text):
- Row 7 (P0e in process): the handoff file EXISTS with status "failed"; its `error` is "execution handoff must be bounded immutable
  metadata"; the step is `failed`, attribution `worker_envelope`, head unchanged. The diagnostic re-compute runs (proof series only)
  and its trace is recorded.
- Row 8 (P0e managed): `done$error` carries the same text read from the handoff (the worker log is no longer required to hold it; if
  it does, it is copied as before); attribution `worker_envelope`, head unchanged.
Rows 11 to 16 as predicted in send 7 (all seven chains of send 7 completed through `da_stage` on the right type): each chain through
`da_stage`; DIA rows typed DIA, limpa rows DIA_LIMPA; the default-RUV rows commit `ruv_corrected` (DIA) and `ruv_covariates`
(DIA_LIMPA) and publish at `da_stage` (`output_files_new` > 0). `protein_ruv_covariates` leaves the publish list (it publishes no
file at the step itself: its figures come from a separate figures action, R/mod_prot_norm_workflow_helpers.R:441-452). The
diagnostic re-compute of a failed in-process step runs for the `proof*` series only; the step record says whether it ran
(`extra$diagnostic_recompute`).
