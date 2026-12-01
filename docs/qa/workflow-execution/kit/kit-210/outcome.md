# KIT-210 outcome

## Step A: declaration of the runner job (written before it was sent)

- **Purpose.** A1 and A2 of KIT-210 4.1 in one job: re-fetch the pinned RUVIIIC 1.0.19 source (CRAN archive and
  the GitHub mirror `cran/RUVIIIC` at c534151f), hash every file, compare the archives with each other and with
  ticket 2.2, record the installed package's DESCRIPTION; check that the installed compiled library zero-fills,
  and only in the direction step, with its negative control.
- **Script.** `step-a/a1a2.R` (this branch). Network: only the two archives the ticket names.
- **Commit.** The branch commit that adds this file and the script: v0.9-staging c03cb02a plus records only, so
  its lock (`packaging/multischolar.lock.json`) pins RUVIIIC at c534151f, as the runner's library action installs
  it (`packaging/r/install-library.R:33`).
- **Request.** `tests: []`, `base_commit: "none"`, `blas: "reference"`, one script, `timeout_minutes: 40`,
  `out_pattern` `\.(tsv|txt|md)$`, `OMP_NUM_THREADS=1`.
- **Ceiling.** Ticket section 11 row A: 15 minutes expected, timeout 40: 1.67 expected, 3.33 ceiling core-hours.
  Attempts: once (VAL-54 for an instrument defect only).
- **What it decides.** GA1 (archives equal and equal to 2.2) and GA2 (every deciding part of A2 passes), hence
  which of A-I to A-IV holds together with the reading of A3 to A5: A-I needs GA1 and GA2 and no library form
  that handles a missing value without zeros (already shown from the source, 2.2 S1, S2, S8); A-III if GA2 fails;
  A-II if the archives show such a form; A-IV comes from the reading A4, not from this job.

## Step A: result (run 45351569441, 2026-11-24)

**Outcome A-I.** Details, file:line evidence and the algebra in `step-a.md`; the job's files in `step-a/`.

- **Observed.** GA1 pass: the CRAN archive copy and the GitHub mirror at c534151f are identical file by file (32 of
  32) and equal to ticket 2.2; the runner's installed RUVIIIC is 1.0.19 built from c534151f. GA2 pass: on the
  installed compiled library, a missing value of a feature that is neither target nor control behaves exactly as a
  0 (`identical()`), a 20 in its place changes the directions and the output (negative control), and the corrected
  values are reproduced to 4e-13 from RUV-III on the zero-filled cross-product. GA3 not applied: Poulos et al. 2020
  not read (E4 open; no outside service from this machine; the job may fetch only the pinned source).
- **Read (shown).** The library has no other missing-value handling; the package passes NA on all four routes and
  fills nothing before the call; the legacy route chooses k on NIPALS-imputed data and corrects on zero-filled data.
- **Corrected in the ticket's text by this reading.** `inst/config/config.ini:87` (5 NIPALS components) is the
  `[ruvCovariates]` section, not the legacy route's setting: the proteomics Automatic sweep uses 5 (function default,
  `R/func_prot_norm_optimization_helpers.R:679`), the proteomics `ruvCancor` method 2 (`R/func_prot_s4_norm_methods.R:135`),
  the lipid/metab sweep the object's stored argument else 2 (`R/func_metab_norm.R:298`). Bears on C7's ncomp; not on A-I.
- **Answer to the owner** (shown / inferred / conjecture): `step-a.md`, first section.
- **Cost.** 11.8 job-minutes, 0.79 core-hours, against 1.67 expected and 3.33 ceiling (row A). One attempt.

### Not checked (step A)

- Poulos et al. 2020 (A3; GA3 not applied).
- The library's `version = "R"` forms on the runner (shown from source only).
- Whether k = 0 reaches the legacy lipid/metab method in practice (ticket 2.9).

## Step C preparation (2026-11-24; no run)

Written against v0.9-staging 53713252 on the coordinator's ruling (option (b), limited): `sim-k210.R`,
`ruviiic-ref210.R`, `score-k210.R` and `declaration-draft.md` (a draft; every measured figure a named blank that L1
fills; the scripts' hashes provisional). The blind lane's three request drafts are on branch `lane-k210-l1`
(`.github/run-tests/drafts/`, outside `requests/`, `package_commit` "BOUND_COMMIT"). Nothing was sent: L1 waits for
E1's bound commit (KIT-190, KIT-196, KIT-201 are not merged on 53713252). Ticket revision 1.3 records C7's component
count per route (the coordinator's ruling), the reported arm C7r5 (about +8 expected / +14 ceiling core-hours), the CRAN
Archive URL and the branch name.

Revised the same day for the auditor's Re-check 1 (R1-01 to R1-16), the coordinator's rulings C-1 to C-5 and the
owner's VAL-156 (the hold or warning per data set): scripts, draft and ticket revision 1.4; the L1 drafts split into
seven requests. No run.

# Step C: the counted measurement (written 2026-12-01; nothing here is a decision: the owner chooses, VAL-144)

Sources: every figure below names its file under `results/` (the counted scoring, run 46624017208, at the bound commit d4cf1a5b), `counted-runs.tsv`, `runs.tsv`, `declaration.md` or `lifecycle-predictions.md`. "Observed" is read from those files; "inferred" is marked.

## 1. Answer in plain words

**Can RUV-III-C run on zero-filled data safely?** Not in general, and the measurement shows how little missing data it takes. The shipped correction (S) sets each missing value to zero when it looks for the unwanted directions. On log2 data a zero is about 20 units from the value it stands for, so the directions are rotated, and part of the unwanted variance stays in the data.

- **Observed (corrected matrix, `results/cells.tsv`, estimand B, 400 data sets per cell).** The share of unwanted variance left after correction, beyond the oracle's, at MCAR 2 %: S 0.183 in P0, 0.136 in P1, 0.181 in L2, 0.183 in M2; at MCAR 10 % in P0 0.376. The contrast is oriented larger = worse and is taken against the shipped correction on complete data. For the five candidates (C3, C4a, C4b, C6, C7) it is negative in those cells, -0.0025 to -0.014 (P0 MCAR 2 %: -0.002; MCAR 10 %: -0.014): they leave no unwanted variance beyond that reference.
- **Observed (power, same file).** At MCAR 2 % S loses 0.246 of power in L2 and 0.306 in M2 beyond the oracle; the candidates' contrasts are -0.008 and -0.014: they lose nothing beyond the reference.
- **Where S is safe (`results/safe-rate-severe-robust.tsv`, the more severe of the two mechanisms, at the true k).** On the declared route class S is safe up to a missing rate of 0.005 in P0, P0r, P1, L1, L2; 0.02 in P3, P4, L1b; 0.1 in P4b; and at no rate in P2, P5, M1, M2, M1b. On the legacy route class the figures are 0.005 (P0, P0r, P1), 0.02 (P3, P4, P4b) and none elsewhere.
- **The condition that would let a user tell (H-rate).** A hold at the safe missing share is validated on both route classes, but it admits only 12.5 % of data sets and holds 87.5 % (`results/h-admission.tsv`). The data-computed condition (H-kappa, kappa* 0.211) is validated on the declared route class, admitting 7.9 %, but fails out of design on P0lo (VD 0.1 % and 0.5 %) and is not supported on the legacy route class. So "safe under stated conditions" is true but covers few data sets.

## 2. The two route classes

**Declared designs (the corrected matrix feeds figures, export and the integration input; the declared test reads uncorrected values with W).** Terminal outcome **T1** (`results/outcome.txt`): S is safe under stated conditions, and three candidates are better, robust to the across-candidate adjustment (`results/rules.tsv`, `decision-table.tsv`).

- **C3, C6 and C7: better than the shipped.** Each passes all four parts of rule 2: no unit materially worse; non-inferior where S is safe; materially better in 19 units on B (C3 also 1 on C*); a safe rate at least S's in every cell. Their safe rate is 0.1 in P0, P0r, P1, P2, P3, P5 (against S's 0.005 to 0.02 or none) (`results/safe-rate-severe-robust.tsv`). Units judged safe: S 69 of 114, C3 90, C7 89, C6 88 (`results/J-robust.tsv`).
- **C4a: trade-off.** Better on B in 20 units, but materially worse on features lost in 10 units, and it loses every feature in some units (section 4).
- **C4b: trade-off.** It fails rule 2 (b), non-inferiority where S is safe (`results/rules.tsv`); it keeps the planted group effect on incomplete features, where the other forms remove part of it (C*, section 5).

**Legacy route (the legacy test reads the corrected values).** Terminal outcome **T2**: S is safe under stated conditions; no candidate is better by the full rule; all five are trade-offs.

- **What gets better (`results/rules.tsv`).** Power in 26 to 29 units and B in 18 to 20 units, mainly the lipidomics and metabolomics cells L2 and M2 at MCAR from 0.5 %.
- **What gets worse.** The false discovery proportion in 38 to 47 units (C3 38, C7 39, C6 41, C4a 41, C4b 47). S's own false discovery proportion at MCAR 2 % is below the oracle's (about -0.05 to -0.17, P2 -0.17) because S misses calls; the candidates return it to about 0 to +0.02, and at value-dependent 10 % to 25 % it is +0.04 to +0.12 for all of them (C3 0.037 and 0.101, C4b up to 0.122) (`results/cells.tsv`, estimand fdp: P0 VD 10 %: S 0.025, C3 0.037; VD 25 %: 0.083 against 0.101).
- **Reading (inferred).** This excess is not the zero-filling. Every candidate that uses no zeros at all shows it in the same units: C3's false-discovery harm is shared by C3, C4a and C4b in 45 of its 45 flagged units; the other candidates flag 48 to 52 units, 45 of them shared (`results/secondary.tsv`, `decision-table.tsv`, columns legacy_fdp_harm_units and legacy_fdp_harm_shared). It is the legacy test, which counts degrees of freedom as if the corrected values were complete (the ticket's A-7), and it needs its own remedy. Removing the zeros restores power and the removal of unwanted variance, and the test's overconfidence then shows.
- **Departure on complete data.** None: 0 of 320 classifications are material or serious (`results/departure.tsv`); C3, C4a and C7 equal S on complete data, C4b and C6 differ by a constant per feature before level restoration (`decision-table.tsv`, on_complete_data).

## 3. Cost to a user, and what each candidate would change

(`results/decision-table.tsv`, `seconds.tsv`.)

| Candidate | Change | Refused units | Seconds per fit against S |
|---|---|---|---|
| C6, mean fill before the call | one line before the library call | 6 (as S: 7) | about S's (L1 0.84 against 0.84 s; M1 2.72 against 2.75) |
| C7, NIPALS-imputed directions | a new estimator | 6 | M1 1.49 against 2.75 |
| C3, complete-feature directions | an estimator and a guard | 13 | M1 0.78 |
| C4a, per pattern | an estimator and a guard | 6 | M1 1.13 |
| C4b, one W, removeBatchEffect | an estimator and a guard | 12 | M1 0.14 |

Call agreement with S (mean Jaccard of the call sets) is 0.87 to 0.92 and the median change in corrected values is about 0.033 log2 units for every candidate (`decision-table.tsv`). Author's reading, for the owner to weigh: on the declared class C6 gives the same gain as C3 and C7 for the smallest change; C3's guard refuses 13 units against 6. This is not a choice.

## 4. C4a under VAL-454 and VAL-455

C4a is kept and its units that lose every feature are classed unusable (`results/unusable.tsv`): M1 at MCAR 2 % (354 replicates, every one with all features lost) and L1 at MCAR 10 % (one scored replicate). A unit that is only partly empty gives no false discovery proportion evidence of "better" (VAL-455); `share_empty` shows it. The cause is arithmetic: at MCAR 2 % on 180 runs only about 4 of 150 features are observed in every run, against a guard of 20. C4a is a candidate whose guard leaves it unable to correct in sparse designs; that is a limitation of the candidate. The replica tally over counted seeds was not used.

## 5. Things not to over-read

- **C4b's C* units are real (KR-01).** C4b's group-effect-removed contrast has means of -1.835e-05 (P0 MCAR 2 %), -5.09e-05 (L2 MCAR 2 %) and +3.31e-05 (P0 VD 10 %) with spreads comparable to the other candidates (`results/cells.tsv`, estimand Cstar; the values were first misread as -1.8, -5.1 and +3.3). The 11 units where C4b is materially better on C* are real: on incomplete features C4b keeps the planted group effect (C* about -0.001, slope 1.001) while S, C3 and C6 remove 0.02 to 0.24 of it; on complete features C4b and C3 are exactly equal and S agrees within 0.003 (result audit re-check). Inferred mechanism: the RUV-III-C forms fit an incomplete target with itself among its controls, and C4b's W comes from the complete features only. Not an instrument defect; no verdict changes (C4b's verdict rests on rule 2 (b)).
- **Part B and the reported parts** (`results/partb.tsv`, `reported*.tsv`): reported only; one generator; no real data.
- **H-kappa coverage (KR-04):** the sensitivity and run-aligned parts admitted no data set at kappa* 0.211 (0 of 6,000 and 0 of 3,198), so the out-of-design test ran only on P0lo and P0hi, where it fails (VD 0.1 % and 0.5 %). Leave-one-shape-out (`results/loso.tsv`) holds in 10 of 14 shapes, admits nothing in P4b, L1b and M1b (so it cannot be tested there) and fails in M1 (one admitted unit not safe).
- **Replication of KIT-185 (E10):** scoped to the bound commit; filter counts, B, C*, A1 and DA columns differ from KIT-185's by KIT-217, KIT-280 and KIT-224 (the E10 file of l1-3, run 46471465572). The counted S figures are a fresh measurement, not a replication.
- **Cosmetic:** the verdict column of `decision-table.tsv` repeats "safe under stated conditions" for S ("safe under stated conditions; safe under stated conditions"). The file is as the scorer wrote it and has not been edited.

## 6. Runs, cost and record

- **Lifecycle L1:** run ids in `runs.tsv` and declaration section 2 (first send 46471452141 to 46471490749; re-send 46514546448, 46514551913, 46514561799; l1-2 for L1R-01 46531698975; scorer proof sends 46538852082, 46557649931).
- **Counted wave:** 73 requests (`counted-plan.tsv`, run ids in `counted-runs.tsv`), 714.7 script core-hours at actuals together with the re-run, plus about 49 of set-up, plus SC 0.55: about 825 spent in all against the 1,500 stop line (expected 835).
- **VAL-54, send 1 of 3 for this item (counted run):** three scripts timed out (k210-c73 B M1b, run 46576572892, 25 minutes; k210-c63 A M1 1-400, run 46578168713, 11,581 s; k210-c69 B P4b 1-50, run 46578188105, 7,800 s). The declaration named this case (job over 1.53 times plan). They uploaded no rows. They were re-run as seven smaller requests k210-r1 to r7 (runs 46610718970 to 46610747756, commit b1976e02), all succeeded; every cell and part covers replicates 1 to R exactly once, apart from one crashed unit: part R (run-aligned), M2, replicate 356, error `f() values at end points not of opposite sign`, a root-finder error while building the mask for that seed (KR-03). It is a reported part; the two M2 run-aligned units have 399 of 400 replicates; no deciding unit is touched, and no other row of the counted run has a crashed status. Cause: part-B and M1 times were estimated from the two- and three-replicate lifecycle runs, which ran with idle cores.
- **Library set-up and fastlimpadpc:** the bound commit pins fastlimpadpc 0ad8c527, the pre-rewrite id of 1e0c919a (same tree 96ea6f49, VAL-463). The set-up of every counted job completed (no job failed before its scripts); the library was fetched by full SHA with no cache, and the logs read (4 of 81 runs, all phases) show fast_limpa_dpc@0ad8c527 installed as 0.1.0 (the logs name the commit only; its tree 96ea6f49 is read from the local clone); no KIT-210 script references limpa (KR-06).
- **Scoring:** SC run 46624017208, 493 s on an Intel Xeon 6973P-C, one attempt, reduced column reading proven byte-identical in run 46557649931 (peak 8.30 GiB against 14.82 GiB).

## 7. Not checked

- The inferred mechanism of C4b's C* gain (section 5) was read from the results, not tested separately.
- Why the run-aligned mask's root-finder failed for M2 replicate 356 (section 6).
- Part B's candidate DA stops (hidden by the script's error handler, declaration section 8).
- The counted rows against the real-data case: one generator, synthetic data, levels about 20; k at the truth.
- Poulos et al. 2020.

## 8. For the change report

No behaviour changes here. What the zero-filling is: the library's own, always applied, in the direction step only (step A). What each candidate would change, with the evidence: sections 2 and 3. The legacy route's k-on-imputed inconsistency (ticket 2.3) is not tested here beyond C7.
