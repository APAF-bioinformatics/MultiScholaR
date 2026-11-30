# KIT-285 step 7a: the Linux regression (run-tests run 46398096715, request kit285-linux-regress-10d126da)

Package commit `10d126da4de9daf47647138deca47ddc4225324e` (kit-285), ubuntu-22.04, reference BLAS, pin `d4e7c4e0`. Conclusion: success; plan 10:14:22Z, results 10:29:45Z: about 15.5 job-minutes (about 1.1 core-hours; expected 2.0, ceiling 3.0).
Declared rule: the regenerated store's `input_sha256` against M1's first, store by store; then output pages and summary hashes against M1's values at eec7adef (`m1-before-values.json`).

| Store | Operation | input_sha256 vs M1 | page hash (2 reps) | summary hash | writer |
|---|---|---|---|---|---|
| S3 (453,984 rows) | native rollup | EQUAL | 0ca98a85... both, = M1 | 1cdc6229... both, = M1 | fast_r |
| S5 (5,846,400) | native rollup | EQUAL | 90257799... both, = M1 | d1d69f32... both, = M1 | fast_r |
| F3 (rolled) | physical filter | EQUAL | 0ca98a85... both, = M1 | 6d930ce6... both, = M1 | fast_r |
| F5 (rolled) | physical filter | EQUAL | 90257799... both, = M1 | a3c79ea4... both, = M1 | fast_r |

Result: "regression: no difference where the inputs were identical": eight of eight runs identical to M1's before-values; all four inputs identical to M1's (as predicted). Stop rule S-5 does not fire: on these inputs the port did not change a Linux output page or summary.
