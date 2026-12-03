# KIT-309 repair round 2 predictions (owner VAL-531..533), committed before the run

Change: the DA tab's not-tested line splits by reason (lipid/metab app route and proteomics): line 1 "Not tested (no value in a compared group)" = old count minus M, line 2 "Not tested (RUV could not correct them, because of missing values)" = M, shown only when M > 0 (line 1 keeps its behaviour: always shown where it was). M comes from the new record field `not_tested_by_ruv` (not-tested features that had a value before RUV or that RUV removed). With no RUV record, nothing changes, so the pinned text of test-kit196 and test-kit204 is unchanged (an owner-decided split that stays invisible at M = 0; their expectation is kept as is). Merge of staging 16a9b1a6 first. Plus the earlier repair (A-01 manifest model, A-05 second comparison, NEWS, A-09).

Base: db73d268 (staging + the previous new file); I re-point it to staging + this round's new file before the run.
- test-kit309-lipid-metab-app-route.R: head all pass; base fails by value in T1 (manifest model, record, second comparison), T9, T10 and T2..T8 as before.
- test-kit308: head pass (new `not_tested_by_ruv` expectation); base (its own file) same.
- test-workflow-analysis-record, test-workflow-omics-da-contrasts, test-kit201-treat-moderation, test-kit196-da-no-value-features, test-kit204-prot-da-not-tested, test-kit172-downstream, test-kit220-da-threshold-consumers: same.
- Stored references moving (VAL-410): the gui-entry journey JSONs hold the summary text; they move only where a run has RUV not-tested rows (none of the synthetic ones do by reading).
