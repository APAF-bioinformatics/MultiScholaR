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
