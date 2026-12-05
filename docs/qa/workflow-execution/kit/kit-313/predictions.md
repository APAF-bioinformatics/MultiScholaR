# KIT-313 predictions for the implementation checks (code half: sections 3, 4, 6)

Written after request (b) was sent and before its results were read (the order of section 6 was not kept for (b): the
request was sent from the implementer's checklist without this file; stated here, not hidden). The validation run of
section 5 is not this file's subject.

Base: staging 1043dd58 (R/ and tests/ equal the tag v0.9.1; 4f8aca08 differs from it by one ledger row only).
Head: branch kit-313.

## (b) the new file tests/testthat/test-kit313-first-pass-cap-and-check.R, base tree plus the file versus head
- Base: every test errors by value, "could not find function" for the new helpers (`ruvFirstPassKeepCount`,
  `ruvFirstPassRankControls`, `ruvFactorDesignCorrelation`, `ruvDesignCorrelation*`, `RUV_FIRST_PASS_PARAMETERS`); the
  tests that use only today's functions with the new arguments (`trxRuvDesignControls` with a share, the lipidomics
  kernel with a share) error with "unused argument" or fail on the missing control-rule name. No test passes on base
  except possibly the T12 guard block, which is inside a test that also reads the new parameters and so fails too.
- Head: all expectations pass, except what an unavailable package skips (`ruv`, `EDASeq`, `RUVSeq`, `edgeR`: any skip is read
  from the table and reported, not counted as a pass).

## (c) dependents, base against head (one process per file, the files that name a changed function)
- Predicted differences, all by design: test-kit129-run-path.R (limpa control rule recorded as `first_pass_least_changed`;
  the transcriptomics first-pass methods sentence names RUVs, not RUVg), test-omic-norm-ruv-design.R (the preset text of the
  first-pass option and its control rule), test-dia-limpa-ruv-rules.R / test-ruv-factor-count.R unchanged (the earlier rule
  name stays accepted), records and marker lists in test-workflow-analysis-record.R and the declaration tests (every RUV
  step now lists `ruv_first_pass_controls`, trx_ruvs also `ruv_first_pass_estimator`).
- Everything else `same`. A dependent that differs and is not in this list is a defect to read, not to excuse.

## (d) R CMD check, base against head
- No new ERROR or WARNING. Possible new NOTE: none expected (new internal functions are `@noRd`, no exported symbol, no
  new Rd). A "no visible binding" note would be a finding.

---

# Section 5 validation: frozen rules, instruments and predictions

Frozen by the commit that adds this section, **before the lifecycle probe (the first request of section 5) and before any
pilot, setting run or acceptance run**. Authority: `tickets/kit/KIT-313.md` r1.7, sha256
`f46d366148e51950b7f217c9519d14349b315aa688666f38fab57d7382435b89` (sections 5.1 to 5.6, with the plan audit's Re-check 4
repairs V-01 to V-05 and U-01 to U-07). The rules of 5.3 (cell classes, failing definition, pools, minimums, per-bound
domains, acceptance per bound), 5.4 (public sets and their guard) and 5.5 items 1 to 8 are frozen **as written in that
revision**; they are not restated here, only the tables the ticket asks to be declared are. A change to any of them after
this commit is a new revision of the ticket, not an edit of this file.

## S5.1 Instruments

Base simulator scripts (commit 35e5a25a, `docs/qa/workflow-execution/kit/kit-124/sim/`, read with `git show` from the branch
`sim-k124-exact`), the byte-identity references:

| File | sha256 |
|---|---|
| `s1_classic.R` | `aa663f768d154ba8c127b93804963ac9975a188e1bd36770804529b3354befda` |
| `s2_limpa.R` | `ae156c62612f0c69453f547addfefb0d6a543952ce89026d7b09e351cc529726` |
| `s3_trx.R` | `70d798508b659395e6b9d200efee27a9f219b56a13be2784dab69f66b27afc38` |
| `s4_lipid_metab.R` | `f4b60a69ac8446780517f2c65bcf3b3362124f306c44678bb882e231bd6109ac` |

Run copies and tooling (`docs/qa/workflow-execution/kit/kit-313/sim/`, this commit):

| File | sha256 |
|---|---|
| `k313_common.R` | `80f76cadd541fd2954240ad1f7a5d93657bff5e3970fb31018899e59fdc78c38` |
| `s1_classic.R` | `88091b4a2eca1c0d94a13a4a2a942db60d3ac7b1b04bf10a88ae53d93e9fa237` |
| `s2_limpa.R` | `5c9da751afd0a8ad2af3ce97a1593927a8f6bd7205e7ecfca477167ec4400169` |
| `s3_trx.R` | `772d6d2204cfdc89fb65fbba84a527d7e80bc76d6aed5fbbb3f88020dc741b7c` (after A3; was `718a46449fd2a1ea08b17355f86ac63aa60ec4bd3d58f6db0a98b90a0d09da45`) |
| `s4_lipid_metab.R` | `76f22f2eb48373c77da70a93cfdb4e08be9c0139bf0d0e872d2a66a61f17be76` (after A1, A2, A4; `5463f8d6e3b5...` after A1, A2, the pin of the pilot requests; was 60dd2f26...) |
| `k313_lifecycle.R` | `5e4aa29670255080c26a61f8fd5774915f41097b804fd94d67e824f1c33bbd69` (after A1; was 05e9ab82...) |

Each run copy carries a header listing its differences from the base; `git diff --no-index` against the base shows only those
hunks (about 52 to 67 changed lines per script). The data generation of every existing cell is not touched: the only edits
inside a generator are branches that exist for more than 3 groups, so a 2- or 3-group cell takes the base code path and draws
the same random numbers. No simulator code was run on a laptop (no R); the lifecycle probe is the first execution.

**New arms** (run on request through `K124_ARMS`, like arms 22 to 24): 31, 32, 33, 34 = the new first-pass arm at shares 0.75,
0.50, 0.25, 0.10, floor 0, k = E (estimator RUVs with the groups as replicate sets through the package's `trxRuvs` in S3, RUV-III
through the classic, limpa and omics paths elsewhere); 41, 42, 43 = share 0.10 with floors 20, 50, 100 (5.5 item 6; evaluated on
S4 and, where the floor binds, S1). Controls come from the package's `ruvFirstPassRankControls` (S1, S2, S4) or
`ruvFirstPassKeepCount(..., "complement")` with the ordered first-pass p-values (S3), and the joint statistic, its reference and
the diagnostics from `ruvDesignCorrelationCheck` (empty limits table), so the arms call the package, not a copy of it.
**Comparator: arm 23 in every simulator** (first pass at the earlier rule, k = E, RUVg in S3, RUV-III elsewhere, no sweep); arms 3,
5 and 6 are not run. Added result columns (all arms; NA where not applicable): `share`, `floor`, `n_controls`, `joint_corr`,
`factor_corr_max`, `check_bound` (the reference), `check_outcome`, `se_inflation`, `generated_share`, `tested_share`,
`generated_true_ba`, `fingerprint`. S4 records, over its two assays, the largest joint statistic and the fewest complete
controls; its `tested_share` equals its generated share (the 150 features per assay are drawn by kind, exact).

**Streams (complete lists; arm stream = seed x 100 + arm number; every new arm number is below 100 and in none of these):**
S1: arms 1 to 17, 22, 23, 24; E stream 0 (seed x 100 is not used by an arm). S2: arms 1 to 17, 22, 23, 24; E seed 100 x seed + 99;
the sweep on arm 3's stream. S3: arms 1 to 17, 22, 23, 24, R = 18, 14E = 19. S4: arms 1 to 17, 22, 23, I = 18, Qs = 19, Qm = 20,
L = 21; E seed x 100 + 99. New: 31, 32, 33, 34, 41, 42, 43.

**Seed index of the new cells** (seed = 100000 + 10000 x index + run): S1, S3, S4: H65 22, G4 23, G6 24, G4-H65 25, G6-H65 26; S2: 25
to 29 (its stress cells count from 11).

**New cells, defined by the overall share of features changed in at least one group** (U-01): H65 = 65 percent changed, 2 groups,
6 per group, otherwise C0; G4, G6 = 4 and 6 groups, 3 per group, 20 percent; G4-H65, G6-H65 = the same at 65 percent. Tested
contrast B - A (S4: all pairs). Mechanisms (no change to C7's bytes or stream): S1 splits the effect set across all non-control
groups for more than 3 groups (a new branch after the 3-group line); S2 extends the contrast vector with zeros and the group
letters to A-F (effects on B only; `limpa::simProteinDataSet` is asked for 4 and 6 groups: whether it accepts them is a lifecycle
observation, not an assumption); S3 splits the `n_eff` signed genes round-robin across B, C, D, ... with no random draw; S4 needs
cell entries only. Tolerance: the **generated** overall share within 0.02 absolute of the declared share (exact by construction);
the tested share after each script's filter is reported without a tolerance (V-03).

## S5.2 Cell classes (N-01) and seed table (V-01)

| Class | Cells |
|---|---|
| assumption-holding | C0, C1, C2, C3, C4, C7, G4, G6, S1, S4, S5, S6, S7, S9, S10, S12, S13, S14 (where defined in a simulator) |
| failing-eligible | C5, S2, S3, S8, S11, H65, G4-H65, G6-H65 |
| not used | C6, and any cell a script does not define |
| confounded (reported, in neither pool) | S4 plate = group |
| held out (acceptance only; assumption-holding) | S5, S6, S7, S9, S10, S14 where defined |
| single-cell strata | G4, G6, C1, C7 |

Seeds (runs, all below 9,001 except the pilot): setting runs 1-1,000 for every cell except the single-cell strata, which are
1..S; acceptance runs 1,001-1,500 for those cells, and S+1..S+A for the single-cell strata (S = max(1,500, ceiling(1,000 / L x
1.1)), A = max(500, ceiling(500 / L x 1.1)), L the exact 95 percent lower bound of the pilot's modal-k share, S rounded up to 100;
S + A at most 9,000, else that stratum is not run at that size and is outside the domain); held-out cells 1-500; **pilot runs
9,001-9,020**; **lifecycle probe runs 9,001-9,005** (inside the pilot range, never an acceptance range). Core cells are C-cells;
S-cells and H65, G4, G6, G4-H65, G6-H65 are stress cells for the cut order of 5.6.

## S5.3 Margins of the share selection (5.5 item 2; one margin per W3 rule; VAL-556 fixes only the FDP margin)

Rule 1 null rate: 0.01 absolute at p < 0.05, 0.002 at p < 0.01. Rule 2 mean FDP: 0.02. Rule 3 share of runs with FDP above 0.10:
0.05. Rule 5 power loss: 0.05 absolute. Rule 6 crashes: 0.01. Rule 7 any-call share in C4: 0.02. Rule 4 reported. In S2, C5 and H65
the mean FDP at most arm 7's plus 0.02 and power at least arm 7's minus 0.05. Each margin is relative to the same omic's 0.75 new
arm and (where the rule has an arm-7 value) arm 7. Margins other than the FDP's are the coordinator's derivation under VAL-555.

## S5.4 Declared table of the decision items (audit P-06)

| Item | Level | Pooled or per omic | Measure | Notes |
|---|---|---|---|---|
| failing run | run in a failing-eligible cell | per omic (one simulator each) | new arm power < half of arm 2's (arm 2 power > 0) | a seed fails when at least one of its share-runs fails |
| warning bound, `warn_above` | stratum (samples per group x groups x k) | pooled over cells of the stratum and over the four shares | smallest value firing on 80 percent of failing share-runs and on at most 10 percent of assumption-holding setting share-runs | minimum 100 failing seeds, else no warning domain |
| refusal bound, `refuse_above` | stratum | pooled as above | smallest value with false refusals at most 2.5 percent on assumption-holding setting runs; at least `warn_above` where one exists | minimum 1,000 assumption-holding seeds, else no refusal domain |
| acceptance of the warning | stratum | selected share's runs of each omic; pooled rate reported | at least 80 percent detection, at most 10 percent false alarms | point estimate decides; exact 95 percent bounds reported |
| acceptance of the refusal | stratum | as above | false refusals at most 5 percent | 500 assumption-holding seeds needed |
| refusal-only stratum | stratum | per omic | warning = the reference capped at `refuse_above` | no separate warning band; stated in the help |
| floor | per omic | arms 41-43 at share 0.10 on S4 (and S1 where it binds) | smallest floor with false refusals at most 2.5 percent and rule 7 met; never below the largest k + 1 seen and 20 | applies as `min(tested, max(floor, keep))` |
| k rules | stratum is by k of the W in the model | all | run measures `num_sv_be` (k = E) only; `sweep_bounded` lands in the stratum of its k | no separate row |
| other presets | per omic | reported | share of runs above `refuse_above` in accepted strata of the other arms | above 5 percent in assumption-holding cells: the owner is told; no code change |

The code half implements these per bound (limits table: `warn_above` with `warn_acceptance_outcome`, `refuse_above` with
`refuse_acceptance_outcome`; plan-audit hand-off U-04).

## S5.5 Predictions P1 to P14

P1 to P14 of KIT-313 5.5 (r1.7) are frozen as written there. For this section they are restated by identifier only: P1 legacy and
(non-transcriptomics) 0.75 cells reproduce the counted first-pass rows; P2 the RUVs estimator removes the transcriptomics collapse;
P3 on S2 and C5 the 0.75 arm exceeds arm 7's FDP by more than 0.02, falling with the share; P4 the selected share stays inside the
5.4 margins; P5 3-per-group strata with k >= 3 fall outside the warning domain; P6 the reference has at most 10 percent false
alarms in the strata with an accepted warning domain; P7 false refusals at most 5 percent in the strata with an accepted refusal
domain; P8 the joint statistic exceeds the per-factor maximum in failing runs with k >= 2; P9 the domain may be empty, per bound;
P10 Quartet's 4-group, 3-per-group stratum is inside the refusal domain if accepted; P11 the counted legacy RUVg public cells
exceed the reference; P12 DIA-limpa is outside the domain; P13 H65 fails more at 0.75 than at 0.25 in every simulator; P14 the
null quantile rises with the number of groups.

**Public group counts (5.5, P10): not determined in this step.** The kit-295 committed records are not in the branches this work
touches, and the public run is not requested here. The counts and each public design's status are to be added to this file
before the first public request; nothing in the probe depends on them.

## S5.6 Ceilings, order, attempts for the lifecycle probe

The simulator ceiling is 500 core-hours in total (VAL-556), inclusive of the probes (superseded for the 5.2 runs by VAL-604: the ceiling is the pilot projection plus 10 percent, recorded in a further ledger row before the setting send; the cut order applies only above 1,200 core-hours, after a report to the coordinator); the public ceiling is 75. **The probe is the
only request sent under this section now**: one script job per simulator plus one deliberate-failure job (five jobs, 40 minutes
each at most). Estimated cost: about 40 runs per simulator (25 in the five new cells with 11 arms, 12 for the identity check
against the base script), at most 5 core-hours for the five jobs together; ceiling declared **10 core-hours** (job minutes x 4 /
60). One attempt; a re-send only for a result-free instrument failure (VAL-54, at most three), each recorded in `runs.tsv`.
**No pilot, setting or acceptance run is sent before the implementation audit.** Run head for the probe: the head of branch
`kit-313` at the time of the request (KIT-312 is not merged; the probe checks the instruments and sets no limit, share or
figure). The setting and acceptance runs use head A (KIT-312 merged, limits table empty) as 5.1 requires.

## S5.7 Predictions for the lifecycle probe (each falsifiable; an instrument failure is not a result)

- **L1 (failure observed).** The `failure` job (the run copy of S1 asked for an unknown cell) exits non-zero, its log holds the
  assertion message, and no result table is written. If the harness records only a start, the probe fails.
- **L2 (completion).** For S1, S3 and S4 the run copy runs to completion on the five new cells (5 runs each, 9001 to 9005, arms 1,
  2, 7, 23, 31-34, 41-43) and every requested arm has a row with a status in every run; no arm crashes. **S2 is the doubtful
  one**: `limpa::simProteinDataSet` has not been asked for 4 and 6 groups here; if it refuses, G4, G6, G4-H65 and G6-H65 crash in S2
  as instrument failures (one correction pass; if the generator cannot be extended without changing the cells' meaning the simulator
  reports the cells not defined and the owner is told). The run copies were written without being executed, so a defect in them is
  also possible; it is recorded and corrected within the VAL-54 limit.
- **L3 (statistic).** The joint statistic is recorded for every ok new-arm row with k > 0, between 0 and 1.
- **L4 (controls).** In S1, S2 and S3 the recorded control count equals `ruvFirstPassKeepCount` of the tested features at the arm's
  share and floor (ceiling rounding in S1 and S2, complement in S3); it falls with the share within a run; a floor arm keeps at least
  min(floor, tested features).
- **L5 (cells).** The generated overall share is within 0.02 of 0.65, 0.20, 0.20, 0.65, 0.65 for H65, G4, G6, G4-H65, G6-H65 in all
  four scripts (exact by construction); a B - A true-effect count is reported per cell and run.
- **L6 (identity).** On C0, C7 and S1 (2 runs, arm 1) every measure of the run copy equals the base script's, and the run copy records
  a fingerprint. If any measure differs, the cell is an instrument failure and the existing data generation is not accepted.
- **L7 (not checked).** The control count and statistic of one run equal a direct package call on the same data (5.1): the probe
  cannot make that call from outside the script; the equality of the count to the keep count (L4) and the unit tests T1, T2 and T9 of
  the code half stand in for it, and this is stated as a weaker check.

## Amendment rows (the frozen L-rows above are unchanged)

**A1 (2026-12-04, after probe 47291586166): run-copy kernel follows KIT-303 / VAL-499.** The probe's S4 job failed because the base
script's own sharing check (`orchestrator_equals_kernel`) compares `runLipidsDA` on an RUV-III-C corrected object with a kernel call
that no longer matches: since KIT-303 stage 4 (`cdf287c4b`, VAL-499) the orchestrator removes the factors RUV-III-C took out from the
residual degrees of freedom (`ruv_removed_k`), an intended, audited contract change. Repair, in the S4 run copy only (the base script
is untouched): `daKernel(removed_k = 0L)` (default 0, so every arm is unchanged) passes `ruv_removed_k`; the orchestrator comparison
takes the value per assay from the package (`ruvDaAdjustmentStatus(...)$k_apply`); the check prints, per assay, the recorded k, `k_apply`
and which of p, q and the significant set differed (`s4-kernel-check.tsv`), so the re-send confirms the diagnosis. The lifecycle
script's identity step runs a temporary copy of the base with its one `checkSharedKernels()` call skipped (the base's sha256 is checked
before that), because the base cannot otherwise reach its cells at this head. New sha256: `s4_lipid_metab.R`
`ef1fe80ac223ec2f750a1af4670f765a0e1cc0837d01472a87e5d3342ae8a82c`; `k313_lifecycle.R`
`5e4aa29670255080c26a61f8fd5774915f41097b804fd94d67e824f1c33bbd69` (the other four files are unchanged). VAL-54 instrument-defect
re-send 1 of at most 3, S4 only, inside the 10 core-hour probe ceiling. Stop rule: if C0 run 1's `k_apply` is 0, or the check still
fails, stop and report; no second fix.

**A2 (2026-12-04, after the S4 re-send 47294912374; coordinator's request; the L-rows are unchanged).** The S4 run copy's sharing check
also requires the orchestrator's rows that have no kernel counterpart to be exactly the features the applied correction recorded as
uncorrected (`ruvRecordedUncorrected(ruv_l@args, assay)`, KIT-308), and prints `n_extra`, `n_recorded_uncorrected` and
`extra_equals_recorded` per assay in `s4-kernel-check.tsv`. The re-send showed 150 orchestrator rows against 141 (pos) and 130 (neg)
kernel rows with identical p, q and significant sets, which implies those extras carry NA statistics; A2 makes the identity of the extras
explicit. Not re-sent for this: it is exercised at the pilot. New sha256: `s4_lipid_metab.R` `5463f8d6e3b525f0fefa726bf3e6254d1a6980c6155281f395cdf847319470ff`.

## Deviation D1 from section 5: T6b is an emulation (rewritten 2026-12-05, after G1 and the implementation audit)
For classic proteomics, DIA (normalisation route and limpa by-rule route) and transcriptomics (RUVg) the T6b check is an emulation in
`test-kit129-run-path.R`, following KIT-312's accepted route (VAL-573): the record is made at the head under the earlier option
(`MultiScholaR.ruv_first_pass_controls = "drop_top_25"`, and `MultiScholaR.ruv_first_pass_estimator = "ruvg"` for transcriptomics), the
first-pass marker rows are stripped (`kit313StripMarker`), the limits table is planted AFTER the record is made, and the record is replayed
through `kitReplayJourney`. Each test asserts that the earlier-rule record has none of the check's or the variant's fields (VAL-592) and that
the replay gives identical states and no mismatch; the limpa test also asserts that the product's `ruv_result` has no `ruv_first_pass`
name. Lipidomics and metabolomics: `test-kit313-replay-091-records.R`, the same route. Reason: no 0.9.1 record of these omics exists as a
corpus journey, and building one is out of scope. The earlier "open point" (the earlier rule writing the check's fields) is closed by G1:
the earlier rule runs no check and writes no field. A byte comparison against a product written by 0.9.1 code is not made: no harness here
runs two commits in one process; the claim rests on the absence tests above and on the code guards.

## Deviation D2 from section 4: T1 and T3
- T1 asks for four cases (trx, lipid/metab, classic, limpa) of "head carries the statistic": `test-kit313-first-pass-cap-and-check.R` holds the
  lipidomics case; the other routes show the statistic in the record in the table A to B tests of `test-kit129-run-path.R`
  (`kit313CheckFields`), which is the coverage for them.
- T3 (guard, no refusal, step complete) is covered by the table A runs of the A to B tests in all five routes (a bound no design exceeds: the
  step completes, nothing is refused), named T3 in their titles.

**A3 (2026-12-05, coordinator decision 1, before the pilot; the L-rows are unchanged).** The S3 run copy's new arms 31-34 called `trxRuvs`
(RUVs on raw filtered counts); the shipped `first_pass_nulls` runs `trxRuvFactors(..., "RUVs")` on upper-quartile counts
(`R/utils_workflow_trx_declarations.R:~573`, N-10), and arm 23 already uses upper-quartile counts. The arms now call
`trxRuvFactors(y, n$log_cpm_tmm, design, controls, E, "RUVs")`. New sha256: `s3_trx.R` `772d6d2204cfdc89fb65fbba84a527d7e80bc76d6aed5fbbb3f88020dc741b7c`. Other files unchanged. The probe
re-send of S3 (all of the S3 checks) is recorded in `runs.tsv` and `spend.tsv` as engineering under VAL-537.

## Freeze addendum (2026-12-05, before the pilot)
Coordinator decisions: no scope cuts; the 5.2 ceiling is set to the pilot's projection plus 10 percent, recorded before the setting send; the 5.6
cut order applies only if the projection exceeds 1,200 core-h and the coordinator is told before any cut; head A is pinned below; KIT-314
does not enter the run head before head B.

## F1 Run head A
Head A (R tree) = `origin/v0.9-staging` 7815b1edc2ef439f619bdd9722f640d983fb2f8e. Requests name as `package_commit` the freeze commit on `kit-313-validation` (same R tree; it carries the A3 sim files). Its `R/` and `tests/` trees equal branch kit-313 14d1d12c3
(Addendum 2 READY): `git diff --stat 14d1d12c3 7815b1edc -- R tests DESCRIPTION NAMESPACE src inst` is empty (read 2026-12-05).
KIT-312 and KIT-315 are merged; the limits table is empty; share default 0.75. If KIT-314 merges into staging before a request, head A
is the commit named here, not the new staging tip (every request names its `package_commit`).

## F2 Pinned files as they stand (supersedes the hash tables above where they differ; A1 and A2 are in the amendment rows)
Base scripts (35e5a25a on `sim-k124-exact`; re-read 2026-12-05, all four equal the pins above). Run copies in `kit-313/sim/`:
`k313_common.R` 80f76cad...c38 (`80f76cadd541fd2954240ad1f7a5d93657bff5e3970fb31018899e59fdc78c38`), `s1_classic.R`
`88091b4a2eca1c0d94a13a4a2a942db60d3ac7b1b04bf10a88ae53d93e9fa237`, `s2_limpa.R`
`5c9da751afd0a8ad2af3ce97a1593927a8f6bd7205e7ecfca477167ec4400169`, `s3_trx.R`
`772d6d2204cfdc89fb65fbba84a527d7e80bc76d6aed5fbbb3f88020dc741b7c (after A3)`, `s4_lipid_metab.R` (after A1 and A2)
`76f22f2eb48373c77da70a93cfdb4e08be9c0139bf0d0e872d2a66a61f17be76` (after A4; the pilot requests, sent before A4, ran `5463f8d6e3b525f0fefa726bf3e6254d1a6980c6155281f395cdf847319470ff`), `k313_lifecycle.R`
`5e4aa29670255080c26a61f8fd5774915f41097b804fd94d67e824f1c33bbd69`. (The table in S5.1 lists the pre-A1 S4 and lifecycle hashes.)
S3 was changed by A3 and is re-pinned above.

## F3 Public groups (P10), read from committed kit-295 records only (`plan-config.tsv`, `declaration-inputs.md` item 34; `data/benchmark/` not opened)
| Design | Groups | Smallest group | Source / status |
|---|---|---|---|
| T-L4 design B (Z168) | 4 (4 materials, 15 batches, 60 units) | 15 | declaration-inputs.md item 34. VAL-556's premise ("p15 and T-L4 have more than 4") differs for T-L4: exactly 4; owner to be told, no decision changes |
| Quartet RNA (balanced, batch) | 4 (D5, D6, F7, M8; 3 per group) | 3 | plan-config rows; per-group size to be confirmed from the committed design table before the public request |
| SEQC A-B (per site) | 2 | 8 if 16 samples per site (samples_per_unit 16) | counted-plan.tsv |
| Schurch full, schurch_n6 | 2 (Snf2, WT) | 6 for `schurch_n6`; full: not read | plan-config rows |
| ST002402 lipid | 2 (B, A) | 6 if 12 samples per unit | counted-plan.tsv |
| p15 DIA / limpa, TMT | NOT determined from the records read | - | to read from the committed design/sample tables before the public request |
Status (inside/outside the calibrated domain) cannot be written until the limits commit; it is a post-run column.

## F4 Public run estimate (ceiling 75 core-h; counted per-request script minutes, `kit-295/counted-plan.tsv`; project minutes x 4 / 60)
Cells per set: four shares plus `first_pass_nulls_legacy` (references reused under 5.1). Audit 2.4's 56 core-h for four shares; five cells
~ 70 core-h before the one-unit lifecycle (at most 2 probes, ~3 core-h) and TMT: leaves ~ 2 core-h reserve against 75. The pre-send estimate
must be written per request after the harness option ids exist (none exist today: `first_pass_nulls_s075`... are in no branch).
Omission order if over: 0.50 cells of all sets, then 0.10 cells of lipid/metab; never `s075`, legacy or TMT.

## F5 Pilot requests
Four drafts in `request-drafts/` (one per simulator; seeds 9001-9020, all cells, arms 1,2,7,23,31-34,41-43; not on run-tests). Projection to
commit per simulator before the setting request (5.6): per-cell seconds per seed from `*-timing.tsv`, k distribution per cell, S and A of the
single-cell strata.

**A4 (2026-12-05, after the audit of the 5.3 analysis script, ruling A2(a) of VAL-605; the L-rows are unchanged).** The S4 run copy appends six columns
to `s4-runs.tsv` and changes nothing else: `k_pos`, `k_neg` (the k of each assay, from the arm's per-assay k), `joint_corr_pos`,
`joint_corr_neg`, `check_bound_pos`, `check_bound_neg` (each assay's own statistic and reference bound; NA where the assay has no W). The
existing columns (`k` the mean over the assays, `joint_corr` and `check_bound` the larger over the assays) are computed as before; the data
generation and every stream are untouched. Reason: with the mean k and the larger statistic, an S4 run whose assays differ in k has no single
stratum (probe 47294912374: G4 run 9004 has k 1.5), and the analysis script (5.3) files S4 runs only where the two assays share k. New sha256:
`s4_lipid_metab.R` `76f22f2eb48373c77da70a93cfdb4e08be9c0139bf0d0e872d2a66a61f17be76`; the other five files are unchanged. The pilot S4 request (sent at the freeze, before this amendment) runs
`5463f8d6...`, so it carries no per-assay column; it is a projection only, and every setting and acceptance request uses the amended file.
Predictions for the 5-run S4 probe re-send (VAL-54 class: an instrument change, 10 core-hour probe ceiling, one send): **AP1** every ok row
of arms 23 and 31-34 with a recorded `k` has `k_pos` and `k_neg` filled, and `k` equals their mean; **AP2** `joint_corr` equals the larger of
`joint_corr_pos` and `joint_corr_neg` (the one that exists where the other is NA) and `check_bound` the larger of the two bounds; **AP3** every
column of the existing set other than `seconds` equals probe 47294912374's value for the same cell, run, arm and subset, or else the
difference is stated and attributed (the R tree of that probe, fc43af95, is older than head A; a difference confined to the joint statistic and
its bound would be that, not this amendment); **AP4** the run keeps the lifecycle checks that passed in the earlier re-send.

**AN1 (2026-12-05, amendment row for the 5.3 analysis script; before any setting request; rulings VAL-605 and VAL-608, provisional with them).**
Script: `docs/qa/workflow-execution/kit/kit-313/analysis/k313_limits.R` on branch `kit-313-analysis` at `96b91956d32f7702639d4ee2fc5e15d5654fdde8`,
sha256 `92224c3f6d9947099d9a72afdcfc370d811f0b37768885d60ecadeaa477853bf` (the meta files of both steps record it, and `accept` refuses a different
script, seed table, limits file or selection file). Tests: `tests/testthat/test-kit313-analysis-limits.R` sha256
`4cf49ed186f21f678303da44ef9a39a511d563cb3ca9e7c70926447054cd330d`; run 47494111817 head 283 passed 0 failed, base 9403f43e (11dd2cac plus the fixtures)
196 passed 29 failed 9 errors (first pair 47493016701 held 6 head failures of one group, corrected once). Rulings enacted: A1 per-stratum seed table
(simulator, cell, S, A; sha256 in both meta files); A2 S4 filed only where the two assays share k (amendment A4 columns), mixed-k runs counted not pooled,
non-integer k and duplicate stratum keys refused; A3 limits and selection sha256 given to `accept` from the limits commit; A4 script sha256 and commit in
the meta; A5 a warning bound exists only inside a refusal domain, and at acceptance a warning whose marks are met is "accepted" only when the refusal is
"accepted", else "withheld" (VAL-608); A6 an S1 floor that binds nowhere takes arm 34's evidence, S2 and S3 ship floor 0; A7 every (rule, core cell, reference)
pair and the S2, C5, H65 stress terms are required; A8 duplicate rows and a missing arm 2 stop the run; A10 reporting tables; A11 no limits row for a 2-group
(simulator, k) whose null quantile rises with samples per group, reported (VAL-608); A12 citation. Readings kept as the auditor read them: R1 no simulator cell
is confounded; R2 S4 limits are written for lipidomics and metabolomics (kernel identity); R3 the `full` subset only; R4 candidate bounds are the observed
values; R5 an empty assumption-holding pool gives no warning domain; R6 a share qualifies only if compared with each named reference (strengthened by A7);
R7 a floor outside any refusal domain has false refusal 0, the denominator is the floor runs inside a refusal domain; R8 a share the acceptance runs cannot
evaluate is not confirmed (0.75 ships). Also stated: share comparisons are point estimates; arm 23 is reported beside the decisive references and does not decide.
S4 probe (amendment A4, run 47493137575, same seeds 9001-9005): AP1-AP4 hold. All 30 existing columns other than `seconds` equal both pilot 47490516011 and
probe 47294912374 on all 550 rows; the six new columns are filled on all 400 ok rows of arms 23, 31-34, 41-43 (k equals the mean, joint and bound equal the larger
of the two assays); one arm 31 run (G4 9004) has different k per assay (2 and 1); 21 of 21 lifecycle checks passed.

**AN2 (2026-12-05, remediation 2 of the 5.3 analysis script, after Addendum 1 of the analysis audit; before any setting request; VAL-614 and VAL-617, provisional with VAL-605).**
Script `docs/qa/workflow-execution/kit/kit-313/analysis/k313_limits.R` on branch `kit-313-analysis` at `ad8dfe487c159bc34dfa2c8e29f4e52b90961493`, sha256
`4f9cc1872a6f83ed0d00683f36c5626ee70c022924dab57cf2568b9b872e5acd` (replaces the AN1 pin `92224c3f...`; the tests are `4d61ec438cd699582e7d82ad1769dc73f341668a2b6a2de2836d9d45271245bc`).
Run 47497645004: head 298 passed 0 failed; base `7673a172` (96b91956 plus the remediation 2 fixtures) 285 passed 13 failed, all in the B1, B2 and B3 fixtures.
**B2, VAL-614 (the definition of "rises", fixed here so it cannot be tuned on the output):** the null-quantile comparison across samples-per-group sizes uses only sizes with at
least 1,000 assumption-holding seeds of that (simulator, k); a rise is any increase between such sizes; where fewer than two sizes qualify nothing is withheld (the adjacent-stratum
rule then rests on the ticket's stated theory, as for 4 and 6 groups). `k313-null-quantiles.tsv` gains `seeds` and `compared` per size. Reading R9: noise can still trigger a rise
between two qualifying sizes and then withholds that (simulator, k) at 2 groups (VAL-608); the alternative of VAL-614 (exact lower bound of the larger size above the smaller
size's estimate) is not used. **B3:** S4 floor rows are filed under the k their two assays share (`k_pos` where `k_pos` equals `k_neg`), the others are counted in `mixed_k_rows` of
`k313-floor.tsv` and never pooled. **B1:** `accept` also compares the set meta's `limits sha256` and `selection sha256` lines with `limits_sha` and `selection_sha`.
**B4, wording corrected:** AN1 said one arm 31 run (G4 9004) has k 2 and 1 across the two assays; the run is mixed in every arm that records k (arms 23, 31, 34 and 41 in probe 47294912374
carry the mean 1.5), not only in arm 31. The arm-2-power-0 fixture documents the ticket's condition; it cannot pin a clause that strict `<` makes redundant.
**Seed table, VAL-617** (the bound of L is the exact two-sided 95 percent lower bound, the ticket's exact-bound convention N-04 and the audit's worked example; it supersedes VAL-616): the committed
`seed-table.tsv` and `seed-table-projection.tsv` (commit `50c40a31f`, unchanged) hold S 1,500 / A 662 for every stratum except S4 G4 at S 2,500 / A 1,203; the set and accept steps take `seeds=` that file and record its sha256.


**PL1 (2026-12-05; the prediction of the frozen pooled rule at acceptance, committed before any script change, before any 0.75-only bound is computed and before `accept` runs; source: limits audit `AUDIT-KIT-313-limits-20261205` finding L1; VAL-631).**
Rule predicted: the limits as committed in `db3ef8cf9` (`refuse_above` is the 97.5th percentile of the null pooled over the four shares and the cells of the stratum), judged on the acceptance runs of the shipped share, which is 0.75 everywhere because no share qualifies (arm 31).
Setting-output false-refusal rate of arm 31 against the committed pooled bounds (audit counts, `full` subset, status ok, finite statistic; acceptance mark 5 %): S1 (proteomics) 5.9 % (3x2 k1, 6x2 k1), 9.7 % and 9.4 % (3x2 and 6x2 k3), 7.6 %, 8.4 %, 7.9 %, 6.6 % (12x2, 6x3, 3x4, 3x6 k1); S2 (two-group DIA-limpa) 9.2 %, 8.7 %, 9.0 % (3x2, 6x2, 12x2 k1) and 3.7 %, 4.0 %, 3.7 % (6x3, 3x4, 3x6 k1); S3 (transcriptomics, all 8 strata) 0 to 1.6 %; S4 (lipidomics and metabolomics, k2) 8.3 %, 9.0 %, 8.1 %, 8.3 %, 7.4 % (6x2, 12x2, 6x3, 3x4, 3x6).
**Predicted acceptance outcome under the pooled rule: 21 of the 32 limits rows rejected** (16 of 27 strata): all 8 proteomics rows, the 3 two-group DIA-limpa rows (3x2, 6x2, 12x2) and all 10 lipidomics and metabolomics rows. **Predicted accepted:** all 8 transcriptomics rows (0 to 1.6 %) and the three DIA-limpa 3-, 4- and 6-group rows (3.7 to 4.0 %). Estimated chance of a pass at 5 %, from normal approximations on the setting rates and the planned acceptance seeds (about 500 to 1,850 null runs per stratum): S1 0 to 0.19; S2 two-group and S4 at most 0.01; S2 6x3, 3x4, 3x6 0.90 to 0.96; S3 about 1. These are predictions, not measurements.
Ruling VAL-631 (2), provisional, owner to confirm: refusal bounds are set on the shipped share only. `accept` is run under both rules and both outcomes are reported against this prediction.

**AN3 (2026-12-05, after PL1 and before any new set run, any `accept` and any computation of 0.75-only bounds; VAL-631 (2), provisional, owner to confirm; limits audit L1, L2, L4, L5).**
**Change.** `k313_limits.R` gains `bound=shipped|pooled` for `set` (default `shipped`). `shipped` sets every stratum's refusal and warning bound, the floor evidence's strata and the VAL-614 null-quantile check on the runs of the simulator's shipped share only (the selected share, else 0.75 = arm 31 where no share qualifies); `pooled` is the AN1/AN2 rule (four shares) and is unchanged. The set meta records `refusal bound rule ...`, the accept meta repeats it. `accept` is unchanged: it judges the final share's runs, and `accept` is run under both rules and both reported. Script on branch `kit-313-analysis` at `737260636489f9c787e0fd605731d71cf41d2dc2`, sha256 `871101c2dbf5f9f19c55f803f000c28ba5e3c2302bfbcc43df08271b6b6cd6a2`; tests sha256 `59c7fa2f242633f49d8111f414e419acde2e44d699212b3e65fa4a52cd5b8078`; pair base `f1ae5e9cf` (branch `kit-313-analysis-base4` = ad8dfe487 plus the new fixtures).
**Basis.** The ticket's wording that the limits are set at the selected share (5.5 item 6, :187) and VAL-631 (2): a bound meant to hold false refusal at the shipped share is calibrated on that share's null; acceptance uses independent seeds, so the test stays held out. **It was made after the pooled prediction (PL1) was known** from the limits audit of the setting output: the change is not independent of that knowledge, and the pooled outcome is reported beside it. Candidate 0.75-only bounds had not been computed when this row was written.
**Decisions taken here, stated before the output exists.** (1) Minimums are counted in seeds on the 0.75 runs; each seed has one run per arm, so a stratum's null seeds are the pooled counts, and failing seeds are those whose 0.75 run fails (they can only fall). (2) The VAL-614 rise check uses the same shipped-share runs, so the limits and the withholding rule rest on one pool. (3) Seed table (sha256 `8c5b556b...191c`) and the data (branch `kit-313-setting-data` commit `c944cb2f1`, manifest blob `03c9cdcc`) are unchanged; the wrapper checks the seed table's full sha256 (L5) and the set run produces both rules from one input, `pooled` serving as a regression check that the new script reproduces limits sha256 `62fd76485f78c4cb692c2587b03f82a509dc1444ffc61c7fd5b4b73a61b6cb1b`.
**Open, for the owner (not decided here).** L2: transcriptomics 2-group k = 2 designs with more than 3 per group inherit the 3x2 bound (6x2 k = 2 holds 216 seeds, below VAL-614's 1,000). L4: whether floor 20 (S1, S4) ships while the share stays 0.75 with no cap (head B).

**AR1 (2026-12-06; the acceptance outcome, read after PL1 and AN3; no limit, threshold, rule or run was changed on seeing it).**
Acceptance step run 47528887122 (run commit `66b95fcd`; script `871101c2`, seed table `8c5b556b`, acceptance data branch `kit-313-acceptance-data` commit `1b8216d2f00485aa07f2ad5daa60e018bc54f96d`, manifest blob `ca2f672f`; package `55afa951` head A, 61 shards, 8 sampled shards matched byte for byte to their run artifacts and found in the merged files). Selection `a6fb38f4` (no share confirmed; final share 0.75 everywhere; floors S1 20, S2 0, S3 0, S4 20).
**Shipped rule (primary), limits `cf34af64`, accepted limits sha256 `d2bee112a6ade3adbb89258e35ba43f8d3742982fe80006e3b0e1cb7b0a9718b`: 29 of 32 rows accepted, 3 rejected** (prediction: all 32 accepted). Rejected: lipidomics and metabolomics 6x2 k=2 (identical rows; false refusal 5.15 %, exact 95 % interval 4.49 to 5.88 %, point estimate decides at the 5 % mark) and transcriptomics 6x2 k=3 (13.76 %, interval 11.32 to 16.52 %). The two proteomics rows predicted possibly not_assessed (3x2 k3, 6x2 k3) were assessed (500 and 501 null seeds) and accepted (3.0 % and 4.19 %). No warning domain exists, so no warning outcome.
**Pooled rule (comparison), limits `c7ad6664`, accepted limits sha256 `bd12ff971764cdefd81d09f7e7aec9fab3c1e47c15cdb76ca2757bcb3d7f6469`: 11 accepted, 21 rejected, against PL1's 21 rejected.** The count matches; the rows do not exactly: proteomics 3x2 k=1 was predicted rejected (5.9 %) and is accepted (4.22 %); transcriptomics 6x2 k=3 was predicted accepted (0 to 1.6 %) and is rejected (8.70 %). Rejected as predicted: the other 7 proteomics rows, the 3 two-group DIA-limpa rows, all 10 lipidomics and metabolomics rows. Accepted as predicted: the other 7 transcriptomics rows and DIA-limpa 6x3, 3x4, 3x6 (3.2 to 3.9 %).
**Held-out cells apart** (S5, S6, S7, S9, S10, S14 enter only the 6x2 strata; description outside the pinned script, run 47529931671, `acceptance-*/k313-acceptance-by-cell-*.tsv`; shipped rule, false-refusal counts held-out versus the cells of the setting): lipidomics and metabolomics 6x2 k2 165/2,140 = 7.7 % versus 41/1,860 = 2.2 %; transcriptomics 6x2 k3 82/142 = 57.7 % versus 16/570 = 2.8 %; proteomics 6x2 k1 119/2,533 = 4.7 % versus 2.4 %; DIA-limpa 6x2 k1 2.7 % versus 2.6 %; transcriptomics 6x2 k1 3.3 % versus 2.8 %; proteomics 6x2 k3 one held-out run. The three rejections under the shipped rule are therefore driven by held-out cells (the out-of-sample part of the test), not by the cells of the setting, which stay at 2.2 to 2.8 %.
**Counting under the frozen rules.** (1) S5 crashes: 2,772 S2 rows of the held-out cell S5 have status crashed, carry no statistic, are dropped like every row whose status is not ok, and are listed in `k313-input-counts.tsv`; S5 is declared below its minimum, and no DIA-limpa stratum rests on it (each has at least 662 null seeds). (2) S4 refusals: 15 rows have status refused (14 of arm 34: C7 1, H65 2, S11 1, S3 2, S6 8; 1 of arm 41: S6), dropped from every pool; arm 34 is one of the four pooled share arms (so the pooled rule loses 14 runs), arms 34 and 41 are not the judged arm 31 (so the shipped rule is unaffected), and arm 41 is a floor arm that `accept` does not read. (3) S4 share-runs with different k in the two assays, 4,728 runs, are counted in `k313-mixed-k.tsv` and never pooled.

**AR2 (2026-12-06; the 3.6 figure map, written AFTER the results were visible; ticket 3.6's rule applied mechanically, no choice involved; coordinator ruling for head B).**
Source of every figure: `limits-shipped/k313-arm-measures.tsv` (sha256 prefix 1eb5f3da; set run 47519364701), arm 31 = the new first-pass arm at share 0.75, k = E (`num_sv_be`), floor 0, in the cell each row cites. The cells come from the rows' own text and `source` strings (the GUI row: "worst cell C5", "power C0"; the consequences row: `fdp_0` = C0, `fdp_03` = C5, `fdp_06` = S3 = rho 0.6, `uncorrected_06` = arm 1 / the shipped No RUV, unchanged). C5 is also the cell with the largest FDP among the cells with true effects (C0 to C3, C5, C7) in every simulator, so "worst scenario tested" still reads true. Rounding as in the rows (FDP three decimals, power two).
| Row (`R/utils_omic_gui_config.R`, `R/func_general_ruv_factor_count.R`) | Simulator | `fdp` (C5) | `power` (C0) | `fdp_0` (C0) | `fdp_03` (C5) | `fdp_06` (S3) |
|---|---|---|---|---|---|---|
| classic proteomics `first_pass_nulls` | S1 | 0.078 | 0.91 | 0.051169 | 0.078028 | 0.286400 |
| DIA-limpa `first_pass_nulls` | S2 | 0.146 | 0.92 | 0.090432 | 0.145931 | 0.297845 |
| transcriptomics `first_pass_nulls` | S3 | 0.083 | 0.77 | 0.048167 | 0.082741 | 0.196809 |
| lipidomics and metabolomics `first_pass_nulls` | S4 | 0.174 | 0.44 | 0.051523 | 0.173711 | 0.505691 |
`sweep_bounded` (the separation rule): no arm of the run measured the first-pass rule with it (arms 31 to 34 and 41 to 43 run k = E only), so the `k_rule_figures$sweep_bounded` entries of the four first-pass rows are removed ("not measured" is said in the row's note) and the consequences rows of arm 40 carry NA (no figure, no arm, no source), as ticket 3.6 requires ("NA where the shipped method was not measured"; no figure of an earlier rule is shown for the shipped one). The consequences gain one row per omic for `num_sv_be` (arm 31); it is not looked up by the check today (the threshold table has no `num_sv_be` first-pass row), it holds the measured figures. The sentences of the notes that quoted other scenarios of the earlier rule ("at most ... elsewhere") are removed; no other scenario is quoted.

**HB1 (2026-12-06; head B readiness note and predictions for tests (b) to (d), written before any request; coordinator rule in force: shipped-share limits, accepted rows only, provisional with VAL-631 (2) / VAL-640).**
Head B = head A (accept record `fd14c8f1e`, R tree of `7815b1edc` plus the unchanged package of the runs) plus ONE code commit `e35a831fa` (after the figure map `5904605eb`). Inputs, all committed: limits `limits-shipped/k313-limits.tsv` sha256 `cf34af64`; accepted limits `acceptance-shipped/k313-limits-accepted.tsv` sha256 `d2bee112` (29 accepted, 3 rejected; the 3 are kept in the table as "rejected" and never apply); selection `a6fb38f4` (no share qualifies, 0.75 everywhere, floors S1 20, S2 0, S3 0, S4 20); measures `limits-shipped/k313-arm-measures.tsv` `1eb5f3da` (arm 31, the 3.6 figures, map AR2); set run 47519364701, accept run 47528887122, script `871101c2`, seed table `8c5b556b`. U-04 (per-bound storage and rules, T8) closed in head A (b2 run 47287498661). Fallback check: `ruvDesignCorrelationStratum` uses rows marked "accepted" only, with equal groups and k; transcriptomics 6x2 k = 3 has no k = 3 row below it, and lipidomics and metabolomics 6x2 k = 2 have no smaller k = 2 row (12x2 is above): no fallback exists for either rejected stratum (new T8 test). Open and unchanged: transcriptomics 2-group k = 2 designs above 3 per group use the accepted 3x2 k = 2 row (VAL-640 (4), owner decision).
Changed by the commit: `R/func_ruv_first_pass.R` (table, floors 20/0/0/20/20 in the order proteomics, dia_limpa, transcriptomics, lipidomics, metabolomics), `R/func_general_ruv_factor_count.R` (consequences, AR2), `R/utils_omic_gui_config.R` (the four first-pass rows: figures, notes, no `k_rule_figures`), NEWS, and the tests `test-kit313-first-pass-cap-and-check.R` (T8 table and fallback, T7 stopping sentence, T12 floors), `test-kit129-run-path.R` (M36), `test-omic-norm-ruv-design.R` (figures, caution, M42). Changed behaviour beyond the 3.6 text: a first-pass design inside an accepted stratum now refuses above `refuse_above` (the point of head B); the default floor is 20 for classic proteomics, lipidomics and metabolomics.
**Predictions.** (b) new and changed test files, base = head A with the head-B test files, versus head B: head B 0 failed, 0 errors in the four files (with `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`); base fails by value in exactly: T8 table (32 rows, 29/3, fallback), T7 stopping sentence, T12 floors, M36 (arm NA, figures), the figure and caution tests and M42 of `test-omic-norm-ruv-design.R`; every other test of the four files passes on both. (c) dependents (files that call the first-pass check, the figure tables or the defaults), base head A versus head B: same pass/fail set on both sides except the files changed by the commit; no new failure; a risk named in advance: a dependent that runs a real first-pass step inside a calibrated stratum with a fixture that follows its groups would now refuse (none known: the fixtures read use k = 1 on lipidomics, where there is no row). (d) R CMD check, base against head: 0 errors on both and identical notes and warnings.
**Booking.** (b) about 2 core-h (earlier b5/b7 21.9 to 71 job-minutes); (c)+(d) one request with the check, about 9 core-h (4 test shards x 2 sides on a reduced file list, check about 25 job-minutes); total about 11 core-h against the ceiling of 15 (core-h = job-minutes x 4 / 60). The earlier full dependents list (35 files) cost 27 to 29 core-h and does not fit; the list is cut to the files that touch the changed functions (named in the request), and this is stated in the result.

**HB2 (2026-12-06; revised head B after VAL-644 (1), (2); predictions before any request).** Code commit of the revision: see the git log entry "head B revision" after `67a46138b` (R tree: `max_samples_per_group` on the limits table, set to 3 on the transcriptomics 3x2 k = 2 row; the lookup honours it; the help sentence of VAL-644 (1)). The (b) run 47544736318 of `e35a831fa` was cancelled (no result, superseded); the (c)(d) run 47544733253 of `e35a831fa` arrived and is kept (8 dependent files: same on base and head, R CMD check identical). Predictions for the revised pass: (b) head: 0 failed in the four files including the new T8 `VAL-644 (2)` test and the changed schema test; base (head A plus these test files): fails in the table, floor, stopping-sentence, restriction and figure tests by value, passes the rest. (c) no new failure in the dependents that call the lookup; (d) R CMD check identical, 0 errors. Booking: 8.9 of 15 core-h are spent on head B (cancelled (b) about 3.1, (c)(d) about 5.8); a full revised pass projects to about 9 (b about 4, (c) about 3, (d) about 1.9), which exceeds the remaining 6.1, so no request is sent until the coordinator decides (reduce to (b) and (d), or raise the ceiling).

**AR2 revision (2026-12-06; head B audit repairs F1, F3, F4; written after the results were visible, no new choice of cell).** F4 (coordinator ruling, replacing the NA of AR2 for S1, S2 and S4): arm 31 equals arm 23 in all 20 cells of S1, S2 and S4, so KIT-124's arm-40 (`sweep_bounded`) figures describe the shipped computation and are kept for proteomics, DIA-limpa, lipidomics and metabolomics (the `k_rule_figures$sweep_bounded` line and the consequences row); NA stays for transcriptomics only (the estimator changed). F3: the `uncorrected_06` figure (No RUV at 0.6) and its source stay on the transcriptomics `sweep_bounded` row. F1: the qualitative note sentences removed by AR2 are restored with arm-31 figures from `1eb5f3da`, checked cell by cell: classic proteomics at most 5.3 % elsewhere (C0 0.0512, C1 0.0507, C2 0.0520, C3 0.0526, C7 0.0511); DIA-limpa in the cells with unwanted variation 7.1 % to 14.6 % (C1 0.0713 to C5 0.1459; C2 0.1081, C7 0.0851) and 9.0 % in the reference scenario (C0 0.0904); transcriptomics at most 5.5 % elsewhere (C0 0.0482, C1 0.0495, C2 0.0554, C3 0.0439, C7 0.0512); lipidomics and metabolomics three groups (C7) 7.2 % and 4.1 % to 6.2 % elsewhere (C1 0.0405 to C2 0.0624; C0 0.0515, C3 0.0589); the 10.8 % of the separation rule in the reference scenario is KIT-124 arm 40 (F4). F2: the help sentence is now the neutral draft "A stop does not mean RUV would harm your data; every other option stays available."

**HB3 (2026-12-06; predictions for the re-run after the audit repairs, code `bc3c0feb6`; ceiling 24 core-h in total for head B, coordinator).** Spent on head B so far: 21.2 core-h (8.9 + 12.3). Measured times of the last (b) (run 47547371384): `test-kit129-run-path.R` 1,562 s head / 1,538 s base (26 minutes a side), the cap-and-check file about 30 s, the omic-norm file about 32 s, each job about 612 s of set-up. A request of the three files costs about 4,500 job-seconds, 75 minutes, 5.0 core-h, which brings head B to 26.2 and is over the ceiling; kit129 head-only plus the two small files both sides is about 4.0 (25.2), also over. Within the ceiling is the two small files, both sides, about 1.5 core-h (22.7): this is what is sent; the kit129 file (the M36 test, changed in this commit) is NOT re-run and needs a decision (head-only 2.5 core-h, or both sides 3.5). Predictions for what is sent: head 0 failed in `test-kit313-first-pass-cap-and-check.R` (T7 with the neutral sentence, T8, T12) and in `test-omic-norm-ruv-design.R` (caution and note sentences, the separation figures restored for classic, DIA-limpa and lipidomics/metabolomics, M42 back to "never not measured"); base (head A plus these test files) fails by value in the table, floor, restriction, stopping-sentence and note tests.

**HB4 (2026-12-06; one-line prediction, ceiling 25 core-h in total for head B, coordinator).** `test-kit129-run-path.R` passes on head bc3c0feb6 (head only, base none; the base side fails by value in run 47547371384).

**AR2 revision 2 (2026-12-06; coordinator ruling after `tickets/kit/audits/CHECK-classic-sim-contrasts-20261206.md`, departing from the 3.6 text; to be recorded in the ledger).** The harness scores S1, S2 and S4 with `limma::contrasts.fit`, approximate for features with missing values or weights, where the shipped test is exact (M29): lipid/metab first-pass FDP at correlation 0.3 is 20.3 % with the shipped code (confirmation round, `confirm-round-results.md:78, :88`) and 17.4 % in the harness. For classic proteomics, DIA-limpa, lipidomics and metabolomics every 3.6 figure and note sentence is therefore the head-A value again (the confirmation round's shipped-code figures, arm 40 in the consequences rows, no `num_sv_be` first-pass row), including the F1 sentences restored with arm-31 numbers one commit earlier: this replaces the first AR2 table and its revision for those four omics. Only transcriptomics keeps new figures from the KIT-313 run (S3 uses edgeR `glmQLFTest`, exact): FDP 0.083 (C5), power 0.77 (C0), 8.3 % at 0.3 and 19.7 % at 0.6, at most 5.5 % elsewhere, NA with the separation rule (the No RUV figure stays). Tests for the four omics are the head-A expectations.
**HB5 predictions (code of this commit; head only; ceiling 28 core-h in total for head B).** `test-kit129-run-path.R` (M36) and `test-omic-norm-ruv-design.R` pass on head, 0 failed. The kit129 head-only request of `bc3c0feb6` (47555490436) is cancelled and superseded by this commit's.

**HB6 (2026-12-06; audit Addendum 1 small fixes, one commit).** `test-omic-norm-ruv-design.R` passes on head (head only, no base run), 0 failed. Restores the two transcriptomics clauses still true on arm 31: 7.8 % of unchanged genes with p below 0.05 in C5 (null_p05 0.0776, `1eb5f3da`) and power equal to arm 2's in C0 to C7.

**HB7 (2026-12-06; merge check, an integration item with its own ceiling of 12 core-h, not KIT-313 science spend; KIT-313's 210.47 of 215 stays closed).** Merge `a644d0d50` (head B `f2942d43b` plus staging 71c7ea07, no conflicts); base = staging 71c7ea07efd764f82a0970e2cb6cf6bfa28c480c, head = a644d0d50, both sides throughout, env MULTISCHOLAR_TRX_MANIFEST_NOTE=1, R CMD check on both sides. Versus staging the merge differs in six files only: `R/func_general_ruv_factor_count.R`, `R/func_ruv_first_pass.R`, `R/utils_omic_gui_config.R`, `test-kit129-run-path.R`, `test-kit313-first-pass-cap-and-check.R`, `test-omic-norm-ruv-design.R`.
**Projection** (measured times: kit129 1,553 s a side; cap-and-check 31 s; omic-norm 33 s; the earlier dependents 1,063 s for eight files; set-up about 570 s a job): compute about 45 minutes a side for the 14 test files below, 2 shards a side (set-up about 38 minutes), check about 31 minutes, plan and results about 3 minutes: about 160 job-minutes, 10.7 core-h, under 12. No dependent dropped.
**Files (16 requested):** the three changed test files; `test-omic-norm-module.R`; and the dependents found by grep: kit127-omics-ruv-factors, kit174-ruv-grouping, kit201-treat-moderation, kit304-prot-ruv-default, kit313-replay-091-records, kit314-batch-omics, -trx, -options, -audit, -classic, kit315-lipid-metab-ruv-panel, val643-lipid-metab-default-ruv, trx-ruv-designs, prot-ruv-factors-in-model.
**Predictions per file.**
- Changed files, both sides pass in full (0 failed, 0 errors): `test-kit129-run-path.R` head at least 835 passed (the count before the merge; staging's additions only raise it), base fewer by the head-B tests only (M36 rows, the first-pass note and figure tests); `test-kit313-first-pass-cap-and-check.R` head at least 323 passed, base fewer by the head-B tests (T8 table 29/3 and VAL-644 restriction, T12 floors, T7 stopping and neutral sentences, about 49); `test-omic-norm-ruv-design.R` head at least 1,151 passed, base fewer by the head-B transcriptomics note tests and the restored-figure expectations (a few); no failure on either side.
- Unchanged by head B: `test-omic-norm-module.R`, `test-val643-lipid-metab-default-ruv.R`, `test-kit315-lipid-metab-ruv-panel.R`: identical counts and status on both sides (the lipid and metabolomics captures are the same where VAL-643 (3) is already on base). The other dependents (kit127, kit174, kit201, kit304, kit313-replay, kit314 x5, trx-ruv-designs, prot-ruv-factors-in-model): identical counts and status on both sides, including the failures that both sides already had (kit127 1, prot-ruv-factors-in-model 3 at head A; any others are base failures, not head B's).
- Deltas head B explains: only the three changed test files. Any other file differing between sides is a finding.
- R CMD check: identical on both sides (0 errors, 3 warnings, 3 notes at head A); a finding present on one side only is reported.
- Stored references expected to move (VAL-410, listed, not edited): the first-pass state, table and manifest digests of every omic (the transcriptomics note and figures, the limits table in the records), preset text digests, record marker rows; none edited.
