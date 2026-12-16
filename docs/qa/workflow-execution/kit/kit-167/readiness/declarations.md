# KIT-167 narrower KIT-159 check (VAL-1063): request declarations

Governing text: KIT-167 section 27 (revision 1.14), sections 26 and 26.8. Run branch
`run-k167-validate` from the bind 47a2b7959. Ceiling of the narrower check: 6.0 runner-hours (rh),
counted from the API job durations in `../runs.tsv`; before each send: actual hours plus the
ceilings in flight must be at most 6.0. A request is declared here and committed before it is sent.

## N1 `k167-n1-suite`

- Purpose: the KIT-159 harness suite repeated at the bind (VAL-1063 (i)).
- Commit: the bind 47a2b7959 (`package_commit`; `base_commit` none). One scripts request,
  `extra_packages: ["lintr"]`, `val-tests.R <out> --lint`, script limit 100 min. Ceiling 2.0 rh.
- Decision: 0 failed, 0 errors; lintr no lints; file and test counts printed beside the merge's
  (run 45386625659: 45 files, 274 tests, 2,342 expectations). A failure is a result, read against
  `test-class.tsv`: a failure in a used file stops the check; failures only in unused files go to the
  owner as the pre-drafted question of K167P-12.
- Not rerun on a failing result; an instrument fault with no result: one rerun (VAL-54, section 27 K167P-02).

## N2a `k167-n2a-expect` (fail first)

- Purpose: show that `expect-readiness.R` is not vacuous (K167P-10): on committed-generator fixtures it
  fails every assertion on an empty root (`none`), passes every assertion on one correct fixture, and
  fails exactly the one assertion each mutated fixture breaks.
- Commit: the run branch commit holding `readiness/expect-readiness.R`, `readiness/n2a.R` and the
  B4 tests (nothing of B1 to B3, B5, B6 yet). One scripts request, `Rscript .../readiness/n2a.R
  k167-n2a-out`, script limit 15 min. Ceiling 0.3 rh (narrower check), expected 0.2.
- Decision: every row of `n2a.tsv` has `as_required` TRUE. An assertion that does not fail on its
  mutation, or fails on the correct fixture, is an instrument defect of the script (VAL-54), not a result.

## T0 `k167-t0-tests` (tests first, B4 and the B5/B6 tests; K167P-09)

- Purpose: B4's hand-computed tests, the generator invariants, B5's split-invariance test and B6's
  planted missing-row case, committed before any of construct-v8.R, score-k167.R, checks.R,
  coverage-k167.R and gate-f7.R, shown failing on a tree with none of them.
- Commit: the same commit as N2a. One scripts request, `val-tests.R k167-t0-out --ticket
  docs/qa/workflow-execution/kit/kit-167`, script limit 15 min. Charged to the 18.0 rh account
  (section 26.5 step 4), ceiling 0.5 rh, expected 0.2.
- Decision: every test file fails (the scripts are absent); no file passes.

## N2r `k167-n2r-record` (record phase, K167P-10)

- Purpose: the entry script's record phase on `readiness/draft-inputs.tsv` (one permitted and one
  not-permitted synthetic file, both `repo://`), giving `record/<label>/` (inputs.tsv, library.tsv,
  provenance.json) from which the toy declaration pins its input and library hashes.
- Commit: the run branch commit holding all B1 to B6 and B9 code (a9e858c7 plus the N2 driver).
  One scripts request `val-run.R record <evidence> n2r`, script limit 15 min. Ceiling 0.3 rh (narrower
  check), expected 0.2. Sentinel never printed.
- Decision: `expect-readiness.R --set record` R-01..R-04 pass on the fetched folder. An instrument
  failure with no result may be rerun (VAL-54).

## N2 `k167-n2-lifecycle` (toy lifecycle, K167P-10)

- Purpose: the toy lifecycle through `val-run.R` (`--dataset toy --chunks 4`, units u01..u12, arms ref,
  kern, kernbad, faulty), the `toy-badhash` stage (expect exit 3, `val_input_hash_mismatch`, no run), and
  `val-run.R check`, then `expect-readiness.R --set toy` (N2-01..N2-16) by `readiness/n2-driver.R`.
- Commit: the run branch commit whose last commit alone adds the two toy stage folders
  (`readiness/toy`, `readiness/toy-badhash`; release_commit the bind 47a2b795, library_sha256 from the
  N2r record). One scripts request, `n2-driver.R k167-n2-out`, script limit 20 min. Ceiling 1.0 rh,
  expected 0.5.
- Decision: all 16 toy assertions pass. A failed assertion that names a harness behaviour is a result
  (the check stops, K167P-08 if a step is refused); one that names the toy ticket, driver or declaration
  is an instrument defect (VAL-54: rerun after a fix, narrower check at most three).

### N2 rerun 1 of 3 (VAL-54, instrument defect)

Attempt 1 (run 49913770550) refused both stages with `val_spec_invalid`: the declaration's `stage` and its
folder must be `lifecycle` or `counted`, the toy used `toy`. The toy and bad-hash evidence folders are now
`readiness/toy` and `readiness/toy-badhash` with the stage folder `lifecycle` inside; the driver passes the
evidence folder and `lifecycle`. Everything else as declared above. Ceiling 1.0 rh, cumulative narrower
total after attempt 1: 0.626 rh plus N1 in flight.

## N3 `k167-n3-check` (R CMD check, VAL-1063 (iii))

- Purpose: R CMD check of the package with all KIT-167 harness-folder code (B1 to B6, B9) beside the
  same check of the bind with the whole `docs/qa/workflow-execution/kit/kit-167` folder removed.
- Commits: `base_commit` 1fe62efe (side branch `k167-n3-base`: the bind 47a2b795 as parent, the KIT-167
  folder removed, no other change); `package_commit` the run branch head named in the request. `check: true`,
  no tests, no scripts. Ceiling 2.0 rh.
- Decision: the same notes, warnings and errors on both sides, in particular none from the KIT-167 folder.
  One `.Rbuildignore` line is the single allowed correction (VAL-54: a valid difference gets one
  correction pass, then the check stops and is reported).

### N2 rerun 2 of 3 (VAL-54, instrument defect)

Rerun 1 (run 49918107325) refused with `val_declaration_not_committed_alone`: one commit added both toy
stage folders. Now `readiness/toy-ok/lifecycle` and `readiness/toy-bad/lifecycle`, one declaration commit
each; the driver passes `toy-ok` and `toy-bad` as evidence folders. Nothing else changed.
