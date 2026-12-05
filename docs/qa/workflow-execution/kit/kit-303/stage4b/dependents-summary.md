### Tests (head): 98 files; passed 14241, failed 583, errors 13, skipped 103; ok 76, failed 22, timeout 0, crashed 0

### Tests (base): 98 files; passed 14173, failed 578, errors 10, skipped 103; ok 76, failed 19, timeout 0, crashed 0, absent 3

### Base versus head: same 93, new-failure 2, message-changed 0, count-changed 0, fixed 0, only-on-head 3, compare-error 0
**Not clean under the rule**: see the rows below and compare-failures.txt

| file | base p/f/e/s | head p/f/e/s | verdict | tests | note |
|---|---|---|---|---|---|
| test-kit303-applied-k-record.R | 0/0/0/0 absent | 28/0/0/0 ok | only-on-head |  |  |
| test-kit303-entry-points.R | 0/0/0/0 absent | 10/2/0/0 failed | only-on-head |  |  |
| test-kit303-legacy-da-adjustment.R | 0/0/0/0 absent | 53/0/0/0 ok | only-on-head |  |  |
| test-lipid-08-s4-da-analysis-methods.R | 20/0/0/0 ok | 0/0/3/0 failed | new-failure | new-failure: lipid S4 differentialAbundanceAnalysis methods return named DA result objects; new-failure: lipid S4 differentialAbundanceAnalysisHelper sanitizes numeric group names and restores result labels; new-failure: lipid S4 differentialAbundanceAnalysisHelper falls back to namespace runTestsContrasts; counts: lipid S4 differentialAbundanceAnalysis methods return named DA result objects (pass |  |
| test-prot-ruv-factors-in-model.R | 312/0/0/0 ok | 309/3/0/0 failed | new-failure | new-failure: an object without the declaration is tested exactly as today; counts: an object without the declaration is tested exactly as today (passed 7 -> 4, skipped 0 -> 0) |  |

**Run outcome: success** (every head file ran to completion; failing expectations, if any, are in the tables)
