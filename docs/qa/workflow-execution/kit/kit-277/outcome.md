# KIT-277 outcome (implementer): READY FOR THE IMPLEMENTATION AUDIT (current decision; the earlier stop record is kept below)

Branch kit-277: code 53e4c745 (first code stage) and the one correction pass, spent: tests-only b1a67c44, code 174a62db (R/utils_workflow_dia_sessions.R,
`refreshDIANativeSummaryArchive` only). Base trees: dfffaa0b (tests-only, R/ = staging 38443af8) on branch kit-277-diag-base.
Core-hours used: about 144.0 of 200.00 (runs.tsv: 86.55 before R2 of the correction pass, 57.46 for it).
Record repairs of 2026-11-30 follow AUDIT-KIT-277-impl-20261130 (findings I01 to I10); the ticket file KIT-277.md carries the matching revision note.

## Acceptance criteria with evidence (ticket section 8)
| # | Result | Evidence |
|---|---|---|
| A1 | met | tests-only runs on the old code: R1 45777669520, re-send 45789773919 (0 errors), R1c 45797066259, correction-pass R1 45837030184 (new file 88 passed 164 failed 1 skipped 0 errors; O5's four lines and P4's replaced line fail by value; O4's two lines pass; KIT-247 file 170/16; guards G2, G3, G4 pass). P4's head-rule line is evidence on the label-free lane only (prot_tmt, prot_dia, prot_dia_limpa pass it on the old code: their heads are at the cleanup state) |
| A2 | met | SG1 45797086832 (S1 rows, G2, globals: held), correction-pass R2 45851275020: F1 to F7 and F2b pass on the head (new file 252 passed 0 failed 1 skipped). The reopen clause of A2 (row F2b: the box shows the saved formula after a project reopen) is checked by reading only, no real reopen ran; a coordinator-accepted departure (audit I05) |
| A3 | met | R2 45851275020: O1, O2, O2b, O3, O4, O5 pass on the head (the first R2 45804909404 had O4 x2 failing: the defect below, repaired) |
| A4 | met | R2 45851275020: P1 to P9 pass on the head (P4 on four lanes, P5/P6 on two) |
| A5 | met | R2 45851275020: F5, F6, R1 (C03, C04, C05) pass |
| A6 | met | R2 45851275020: 135 files, 4 shards per side: 133 `same` (including test-gui-entry-proteomics.R 92 passed / 101 failed on both sides with identical messages, test-kit216-prot-session-after-enrichment.R, test-kit206-prot-norm-export-guard.R, test-workflow-native-session.R, test-omics-module-globals.R), `fixed` 2 (the new file 88/164 -> 252/0; test-kit247-design-resave.R 170/16 -> 186/0); no new failure, no message changed; R CMD check identical (0 ERRORs, 3 WARNINGs, 3 NOTEs on both sides, none only on one). No stored GUI-entry leaf moved. Tables: tables/cp-r1/, tables/cp-r2/ |
| A7 | met | behaviours are VAL-345's; the texts are drafts for the wording pass (VAL-41). No wording.md exists for this ticket on the branch (none was created; the user-facing texts are in the code and quoted in the ticket section 5) |
| A8 | met | NEWS.md (unchanged by the correction: its text still says what the code does; the defect fixed existed only on this branch), ledger row VAL-<merge> (the refresh fix added to the TEXT, run ids added), this file with "For the change report" below |

## The defect found and closed by the correction pass
After an organism Save (which removes the annotation and sets the DA back, publishing a new head), Save Workflow Arguments re-exported the
session archive through `refreshDIANativeSummaryArchive`. That refresh re-used the earlier export's stored metadata, which still declared
`source/uniprot_dat_cln.RDS` (and `aa_seq_tbl_final`); the file had been removed, so the export failed with "saved table changed during read"
(`saved_entity_corrupt`, from `workflowTableFileIdentity`) and left `export_pending` set. The next DA run was then refused ("session outputs are
pending; retry export before dependent actions"), and the retry path (Export Session State resuming the pending request with the stored
metadata) would have written the earlier organism's annotation file back. The fix (174a62db): the refresh takes `aa_seq_tbl_final` and
`uniprot_dat_cln` from the current bus into the metadata and writes them in its `prepare_outputs` as the user's export does
(R/mod_prot_norm_session_helpers.R:256-261). Closed: row O5 and O4 pass on the head in R2 45851275020. On the base the refresh at that press
DOES run and completes, because the annotation file is present (the head entity differs there too; diagnostic 3 base: `refresh returned`,
publication complete, `export_pending` NULL, generation equals the head); this corrects the audit's and the earlier reading's "no refresh on the base".

## The three diagnostics (outside the correction pass; nothing was judged by them; gated by MULTISCHOLAR_KIT277_DIAG, unset in R1 and R2 of the pass)
1. 45825080961 (tables/diag): on the head `da_results` is `<none>` and the DA status "none" from point A to F; the head's DA arguments never changed;
   on the base the DA is current and a new one is made at D.
2. 45829015562 (tables/diag2): the head's DA press at D raised `saved_entity_outputs_pending` from `assertDIAExportReady`: "session outputs are
   pending; retry export before dependent actions"; the request itself was right (385-row annotation of the new organism); on the base the press
   completed with the earlier organism's 400-row annotation.
3. 45832463890 (tables/diag3): at B3 on the head the Save's refresh was called (owned generation differs from the head), `runDIANativeSessionExport`
   raised `saved_entity_corrupt` "saved table changed during read" (call `workflowTableFileIdentity`), the Save console printed "SESSION SUMMARY
   ERROR: saved table changed during read", `export_pending` was set ("outputs_pending") and stayed set to F3; on the base the same press refreshed
   and completed.

## Corrected attribution
Every Copy refusal in scenario O4 from point B to F (on the head, before the repair) carried the "files no differential analysis of this session
made" text (`summary_da_files_unmade`), raised because the DA status was "none"; the "earlier table" (stale) text quoted in the first stop record
belongs to the P4 prot_lfq Copy press after the FASTA cut, not to O4.

## Ruling K (P4 prot_lfq): old and new text
Old: `expect_false(out$record_da)` (the analysis record lists no DA after the FASTA cut). New: the digest of `source_dir/analysis_record.json` is
unchanged across the Save Workflow Arguments press after the FASTA cut (`expect_identical(out$record_digest_after, out$record_digest_before)`): the
press is refused by the head rule and writes no record. On the old code it fails by value (the Save writes a record: digest 00ef609e... against
"<none>"); on the head it passes. The product is as built (the DA is stale after the cut, like KIT-247's design cut).

## Earlier expectation edits (old and new text)
W288a (prot_lfq, lipid_canonical), W288b and P8 as listed in "Expectation edits" below (unchanged by the correction pass). CORRECTED
2026-11-30 (audit I01): the earlier sentence "No test was removed, wrapped or weakened" was wrong. The edit of W288a deleted two expectations,
`expect_identical(out$history, out$before$history)` and the matching `head` check (staging lines 723-724); both still hold under the restored
behaviour. They are put back in the follow-up commit (as `out$after$history` / `out$after$head`; the file is predicted 190 passed / 0 failed on
the head, 186 + 2 lines x 2 lanes). Nothing else was removed, wrapped or loosened.

## Departures
4 shards per side (the 300-minute job limit; the register's 6 was for 80 minutes); instrument repair 1 of 3 used (the first R1's mechanics); the
organism-rule defect (G4) was fixed before any code run; the P4 head-rule expectation is evidence on the label-free lane only; correction-pass
R2 used a hand-built round-robin order from order4.json (test-gui-entry-proteomics.R into the lightest shard; test-kit247-resave-no-session.R
moved to the last shard to keep round-robin sizes; no effect on results). Run mechanics for the correction pass R2: the manual dispatch I made
first (45851245871) named the request by path and was refused by the plan job in 10 seconds; the push of the request file had already started
run 45851275020 (the one judged); my second manual dispatch (45851825330) was cancelled in its plan stage before any test job (0 job-minutes). No
result was discarded or re-run.

## Departure added by the audit (I04)
All three stages landed in ONE code commit, 53e4c745, before SG1 ran; SG1 (45797086832) ran the S1 rows with the stage filter on the complete code.
Ticket section 4.0 asks for one commit per stage with SG1 after stage 1 and no later stage before it holds. This is a declared departure; the
outcome is unaffected (SG1 held and R2 judged everything).

## For the change report
As in the earlier text below, plus: Save Workflow Arguments after an organism Save no longer fails to refresh the session file and no longer
blocks the next differential analysis; the session file written after the organism Save holds no annotation and no differential analysis folder.
**Behaviour change (audit I03).** An Import Existing Design whose new `.fasta` cannot be processed now REFUSES the import with "Error during
import: The new FASTA file could not be processed: ..." (the bus and files are put back); before, the older FASTA table was used and the
unapplied file was recorded. It reaches every Import Existing Design into a project that holds a FASTA table, including a non-standard FASTA whose
mapping needs the network. It is not in the ticket text; it follows Q03 (R/mod_prot_design_import_helpers.R:157-159). Stated in the NEWS entry.
**Code references at the fix commits (audit I05a; the register lists them).**
- 53e4c745: `R/mod_prot_design_import_helpers.R:72-164`, `:344-414`, `:424-466`, `:773-962`; `R/utils_workflow_omics_design.R:403-438`,
  `:586-613`, `:657-800`; `R/utils_workflow_dia_da.R:50-51`, `:675-684`; `R/utils_workflow_dia_enrichment.R:594-641`;
  `R/mod_prot_da_handlers_run_analysis.R:72`; `R/mod_omic_da.R:136-137`; `R/utils_workflow_omics_declarations.R:2355`.
- 174a62db: `R/utils_workflow_dia_sessions.R:1830-1842`.

## Not checked
Limits added by the audit (2026-11-30):
- (I02, known limit) A FASTA added to a project that holds no FASTA table is NOT detected on a re-save: the Save says "Design saved; nothing
  changed." and ignores the file (`R/mod_prot_design_import_helpers.R:785` gives the source "fasta"; `:833` accepts only "fasta_new" and
  "folder_rds"). Ticket 4.3 says a project with no recorded FASTA and a new one IS a change, so this sub-case is open; no row covers it (P1 to P9
  all start with a table); it is no regression from the base. A follow-up ticket.
- (I09a) The differential analysis's fetch of the new organism's annotation holds only within one application session: `uniprot_annotation_removed`
  is a bus field (`R/utils_workflow_dia_enrichment.R:596`); after a project reopen between the organism Save and the DA run, the DA runs with
  accessions and no notice until enrichment fetches.
- (I09b) The enrichment tab has no head-following observer (`R/mod_omic_enrich.R:480-506`): it keeps showing, and offering for download, the
  earlier organism's results (its download names the earlier run's taxon) until a new Run; the status is pending and the Run is refused. This is
  KIT-216's behaviour for any table change.
- (I09c) The refreshed session archive keeps the earlier export's `config_list`, `contrasts_tbl` and `design_matrix`: after a formula Save its
  metadata states the earlier formula while its staged head holds the new one (KIT-216's refresh design).
F2b (no real project reopen: the row asserts `omicDaDesignFormula` and the head marker); P5 (the worker path is not drivable under testServer;
R/utils_workflow_execution.R:2842-2859 read); the Export Session State button press itself (its guard is the shared head rule); lipidomics and
metabolomics session export with no DA; a session opened from a file cannot see an import's formula change; Windows; real data.

## Notes from the audit (no action for merge)
- I06 (conventions divergences, recorded): two new `rlang::abort`s have no condition class (`R/utils_workflow_dia_enrichment.R:603`,
  `R/mod_prot_design_import_helpers.R:158`); `fetchProtDaAnnotations` catches every `error` and recovers with a notice and no `logger` line
  (`:635-640`); 30 added lines exceed 100 characters (the surrounding KIT-247 code uses 120). Kept to follow the existing idiom.
- I07: P4 checks the DIA and DIA-with-limpa cut state only as "not the design" (lfq and tmt pin `protein_s4_initial`); by the stored histories the
  rule gives `protein_s4_created` and `log2_matrix`, as the route table says.
- I08: about 330 lines of env-gated diagnostic scaffolding stay in `test-kit277-resave-carried-through.R` (`kit277Diag`, `kit277ExportState`, the
  traced wrappers, the always-skipped "diagnostic 3 (not a row)" test; `dalog` writes a temp file unconditionally). Declared in the correction pass;
  a later tests-only cleanup.
- NEWS: the sentence "the next differential analysis or enrichment fetches" is changed to "the next differential analysis in the same application
  session fetches" (I09a), and a clause states I03. DRAFT for the owner's wording pass (VAL-41), as every text of this ticket.

## Overlap and candidates
- kit-228: the integration input is removed at this ticket's organism Save (`carryProtDesignOrganism`).
- kit-276: a pending line in the same function `refreshDIANativeSummaryArchive` (its I01 repair in the RUV branch, about 10 lines from this
  ticket's hunk): a hand merge for whichever lands second.
- Candidate outside this ticket: a session export at a DA-state head with a stale DA still packs the DA folder
  (R/utils_workflow_dia_sessions.R:1782, `collectDIANativeGuiFiles`, condition `!is.null(snapshot$da_results)`).

Records changed by the finishing step: runs.tsv (run ids, minutes, core-hours, total), tables/cp-r1/, tables/cp-r2/, predictions.md (the ceiling
line), the ledger row VAL-<merge> (text only: the refresh fix, the run ids), this file. NEWS.md: not changed (still true).

---- Earlier record (stop at stop rule 3, kept as written; superseded where stated above) ----


Code commit 53e4c745 on branch kit-277 (tests-only trees 6aeb21e6, 55aab0cc, 5e4f86dc, f16edb13 before it).
The one correction pass is UNUSED. Core-hours used: about 71 of 200.00 (R1 7.73, re-send 2.87, R1c about 3.0, SG1 about 1.9, R2
about 55; expected total was 68.95 without the extra runs).

## What was observed (run ids in runs.tsv; tables in tables/)
- R1 45777669520 (old code): new file 47 passed, 93 failed, 10 instrument errors; KIT-247 file 16 failures, all in the edited
  W288a x2 and W288b. Re-send 1 45789773919: 0 errors; F4, P1 to P6, R1b and P8 all fail by value on the old code.
- R1c 45797066259 (old code, new lines): the Copy-press lines and the P4 head rule (prot_lfq) fail by value; G4 passes on both sides.
  **The P4 head-rule expectation passes on the old code for prot_tmt, prot_dia and prot_dia_limpa (their lanes stop at the cleanup
  step, so the head is already not a DA state): it is NOT EVIDENCE for those three lanes and is discriminating only on
  prot_lfq. Not adjusted.**
- SG1 45797086832 (code): new file 113 passed 0 failed 17 skipped (S2/S3); globals 14 passed 0 failed. Held on the first run.
- R2 45804909404 (head 53e4c745, base f16edb13; 134 files, 4 shards per side, check both): 132 files `same`; test-kit247-design-resave.R
  `fixed` (base 170 passed 16 failed, head 186 passed 0 failed: W288a x2 and W288b); R CMD check identical (0 ERRORs, 3 WARNINGs, 3
  NOTEs; none only on one side); no stored value moved. Failures in other files are identical on both sides (unchanged).
- **MISS against the prediction "the new file passes every row on the head": 241 passed, 3 failed (verdict `message-changed`).**
  1. O4 (prot_dia, after an organism Save and the DA and enrichment runs again): `copy_after` is "refused" (expected "allowed") and the
     Copy press after the re-run raises "Copy error" (expected none). The log's message for it is "The differential analysis was run on an
     earlier table, not the current one" (the DA status is "stale" after the re-run). On the old code both passed. Cause NOT diagnosed (no
     R locally, the run keeps no state). Candidates read: the order of the test (an enrichment press that is refused, then the DA run, then
     enrichment) or a real defect of the head after the organism Save (a re-commit of the head by the DA run or the Summary Save changing
     the DA's source table components). It must be treated as a possible product defect until a diagnostic shows otherwise.
  2. P4 prot_lfq: `record_da` is TRUE after the FASTA cut (expected FALSE). By reading `buildWorkflowAnalysisRecord`
     (R/utils_workflow_analysis_record.R:556-566) lists the DA whenever `snapshot$da_results` is set, with no currency check, and the FASTA
     cut (`selectWorkflowStateReference`) leaves `da_results` in place (the DA is "stale", which the same row asserts and which passed). Re-check
     2 states both "the DA becomes stale" and "the record lists no DA"; they cannot both hold without either clearing `da_results` at the cut
     (then the status is "none", not "stale") or a currency check in the record. **Needs a ruling.**

## Expectation edits (old text -> new text)
- W288a (prot_lfq, lipid_canonical): "a formula-only re-save asks nothing, resets nothing and says nothing changed" -> "asks, sets the
  differential analysis back and the next run fits the new formula" (question asked and confirmed; notice "Formula saved."; DA status
  "pending"; no DA reference; the DA run's recorded formula `~ 0 + group + replicates`).
- W288b: "asks nothing, applies nothing and says nothing changed" -> "asks, and Save applies the new organism and removes the earlier
  annotation" (taxon 10090, "Mus musculus", NULL annotation, "Organism saved.", history and head unchanged).
- P8 (new file, instrument repair of R1): old `expect_error(runOmicsDesignResaveGate(NULL, "unchanged", TRUE, ..., limited = limited),
  class = "omics_design_resave_unconfirmed")`; new: the same call captured by `tryCatch(..., error = function(e) e)` and
  `expect_s3_class(condition, "omics_design_resave_unconfirmed")`. The class asserted is the same and any other error still fails the
  row; on the old code it errored ("unused argument") and now fails by value. Nothing is weaker.
No test was removed.

## Departures and rulings recorded
- Four shards per side (the job limit is 300 minutes), not six. Instrument repair 1 of 3 used (mechanics only). The organism rule found
  defective by row G4 (asked on a name-only difference) was fixed before any code run, not a correction pass.
- Coordinator rulings applied: the Copy press itself, the head rule (`assertWorkflowSummaryHeadFinal`, the function the Summary Save
  (:297), Report (:524) and Export Session State (:622) call) asserted by class and text, G4, P8's form.
- Overlap: kit-228 removes the integration input on a Save that writes none; this ticket removes it at the organism Save (carryProtDesignOrganism).

## For the change report
Before: a design saved again with only the model formula, organism, taxonomy id or FASTA file changed was answered "nothing changed" and applied
nothing, so the differential analysis kept fitting the earlier formula, enrichment and the analysis tables kept the earlier organism's annotation,
and an ordinary FASTA file was ignored whenever the project already held a FASTA table; the analysis record could name a FASTA that was not used
on any Import Existing Design into a project holding a table (R/mod_prot_design_import_helpers.R hydrate, staging :80-135, record :437-441).
Now (code 53e4c745): the Save asks, carries the change through (formula committed on the head's settings or placed on the DA tab's box; organism
applied with the annotation removed everywhere and the DA and enrichment set back; FASTA applied and recorded as the file applied; after Accession
Cleanup the history goes back to the step before it), and every full import with a new `.fasta` into a project holding a table now applies that
file (cleanup results can differ on label-free, TMT and DIA with limpa). Evidence: the runs above; limits: the three misses above are open.

## Not checked
- F2b: no real project reopen (the row asserts `omicDaDesignFormula` and the head marker). P5: the worker path is not drivable under testServer
  (the row asserts the project copy the worker reads equals the applied table and the cleanup state's `fasta_sha256`;
  R/utils_workflow_execution.R:2842-2859 read). An existing reopen or worker fixture might carry both: for the auditor.
- The Report, Summary Save and Export Session State presses themselves (the shared head rule is asserted by value; lane prot_lfq only).
- Lipidomics and metabolomics session export with a NULL DA. A session opened from a file cannot see an import's formula change.
- The enrichment tab's `enrichment_da_stale` text names a changed table as the reason; left for the wording pass.
- No stored reference was edited; R2 found none moved.

## Coordinator rulings after the stop (2026-11-27), recorded
- R2's failure output is committed under tables/r2/ (failures-head.txt, compare-failures.txt, compare.tsv, new-file-head.log). The
  log shows which refusal text O4 raised: BOTH of O4's Copy refusals on prot_dia (after the organism Save, and after the DA and
  enrichment ran again) are the "files unmade" text (`summary_da_files_unmade`: "The results folder ... holds differential analysis
  files that no differential analysis of this session made (da_proteins/da_proteins_groupKO-groupWT_long_annot.xlsx, ...Volcano_Plots/...
  and 6 more)"); the "earlier table" (stale) text quoted in the first outcome belongs to the P4 prot_lfq Copy press (the expected
  refusal after the FASTA cut), not to O4. The files-unmade text is raised whenever the DA status is not "current", so after the
  re-run the status is not "current" (none or stale) or the re-run's files do not match: the diagnostic below settles it.
- Miss 1 (O4): a diagnostic outside the correction pass (declared in predictions.md; purpose: read the store at six points; nothing is
  judged by it; ceiling 5.0 core-hours; one send, base and head). The cause is to be read from its log; no repair yet.
- Miss 2 (P4 prot_lfq `record_da`): ruling (K): the product is right as built (the DA is stale after the FASTA cut, like KIT-247's design
  cut; no writer can reach a record that lists it: the head rule refuses the Summary Save, Report and Export there). The expectation
  `expect_false(out$record_da)` was mis-specified (the ticket's 4.3 sentence and Re-check 2's R15). It is replaced IN THE CORRECTION PASS
  (not yet) by the user-level guarantee: the Save press after the cut is refused and writes no analysis record (digest of
  analysis_record.json unchanged), failing by value on the base and passing on the head. The owner is told.
- Departures stated: R2 ran 4 shards per side under the 300-minute job limit (the register's 6 was for 80 minutes; inside the budget).
  The coordinator's ruling R12 = (b) was applied: W288a and W288b are EDITED, not deleted, and the KIT-247 file ran with a
  120-minute file timeout (R1 and R2).
- Outside this ticket, recorded: a session export at a DA-state head with a stale DA still packs the DA folder
  (R/utils_workflow_dia_sessions.R:1782, `collectDIANativeGuiFiles`, condition `!is.null(snapshot$da_results)`).

## Reading of the O4 diagnostic (run 45825080961; tables/diag/head.log, base.log; no repair made)
Head (code 53e4c745) at the six points A to F (after the organism Save; after the first Save Workflow Arguments and Copy; after the refused
enrichment press; after the DA run; after the enrichment run; after the second Save and Copy):
- `da_results` entity "<none>" and `workflowDaResultStatus` "none" at EVERY point, A to F. The DA status is never "stale" and the three
  tests of the status (owner, membership, component difference) are never evaluated ("<no DA reference>"). The "files unmade" text is
  raised because the status is "none" (R/utils_workflow_dia_da.R `workflowDaFilesUnmade`, called by `assertWorkflowSummaryDaCurrent`
  with files = TRUE), as read.
- At A the set-back is as designed (da_results NULL, enrichment marker FALSE). The break is at D: the DA press on the head produced
  no accepted manifest (da_results still "<none>", publication marker "complete", unmade files "<no DA>").
- `commitDIADaArguments` committed nothing: the head entity (d1912228...) and the head's `args$daAnalysisUI` (timestamp 13:16:54, the
  lane's own DA) are identical at A to F. The annotation fetch DID run at D (O2b and O2 pass in R2: the bus table is the new organism's).
- The DA press added two notifications (the list grows 3 -> 5 between C and D); their texts are NOT in the log: the diagnostic
  printed them with `str`, which truncates, and the DA handler's own messages are `cat()` output captured by the lane harness.
Base (the same file on staging's R) at the same points: `da_results` present and "current" at A to C (owner, membership true, component
difference FALSE, ids equal), a NEW da_results entity after D (c3350c25...), the head entity changes at C, D and E (the earlier enrichment
and the DA re-run commit), unmade files empty, publication marker "complete", copy gate "allowed" throughout.
Pointer: the divergence is between the set-back (correct at A) and the DA press at D; by reading the press passes the null check, runs
the fetch (R/mod_prot_da_handlers_run_analysis.R:71) and then does not reach `acceptDIADaManifest` (R/utils_workflow_dia_da.R, accept half),
i.e. an error inside the handler's `tryCatch` (`report_error`: "Error in DA analysis: ...") is the candidate. The log does not show which.
Needed to settle it: one more diagnostic send printing the FULL text of every notification at D (`paste(notes, collapse = " || ")`, a
one-line change to `kit277Diag`) and the error class. NOT done: awaiting the coordinator's word.

## Reading of diagnostic 2 (run 45829015562; tables/diag2/head.log, base.log)
Head, point D (the DA press after the organism Save): the request carried formula `~ 0 + group` and a 385-row annotation (the new
organism's: Entry, gene_names, Organism = "Synthetic test organism", GO columns; taxon 10090), so the fetch worked. Then:
`ERROR class = saved_entity_outputs_pending/rlang_error/error/condition | call = assertDIAExportReady(manager, allow_action = "da") |
message = session outputs are pending; retry export before dependent actions`. The DA handler's console shows "*** ERROR in DA analysis:
session outputs are pending; retry export before dependent actions"; notes at D add "Running differential abundance analysis..." and
"Error in DA analysis: session outputs are pending; retry export before dependent actions". The enrichment at E is refused again (no DA).
Base, same point: the DA request carried the earlier organism's 400-row annotation and the press completed (new da_results).
Source of the error (by reading): R/utils_workflow_saved_exports.R:310-313 (`assertWorkflowExportReady`) aborts when
`manager$.context$export_pending` is set and the action is not a session export. `export_pending` is set at
R/utils_workflow_dia_sessions.R:624 by `runDIANativeSessionExport` and cleared only at :642 when the publication completes.
The press that can start such an export between the organism Save and the DA press is the Summary's Save Workflow Arguments (the test's
`kit277CopyClick`, point B): it calls `refreshDIANativeSummaryArchive` (R/utils_workflow_dia_summary.R:92), which returns early when
`owned$generation` equals the head entity (R/utils_workflow_dia_sessions.R:1811) and otherwise re-exports. On the base the head entity
does not change, so no re-export starts; on the head the organism Save's set-back publishes a NEW head entity (R/utils_workflow_omics_design.R
`setOmicsDaBack`, one `publishWorkflowStateHead`), so the archive generation no longer matches and the Summary Save starts a re-export that
leaves `export_pending` set. The log does not show the Save's own notifications (cleared by the test before Copy), so whether that
re-export failed or is only incomplete is NOT shown; it is the one inference.
Smallest repair (TEXT, not applied; awaiting the coordinator's word): see the hand-back; the test evidence is O4's existing lines.
