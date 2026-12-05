### Tests (head): 7 files; passed 1068, failed 4, errors 0, skipped 1; ok 5, failed 2, timeout 0, crashed 0

### Tests (base): 7 files; passed 1022, failed 1, errors 0, skipped 1; ok 5, failed 1, timeout 0, crashed 0, absent 1

### Base versus head: same 5, new-failure 1, message-changed 0, count-changed 0, fixed 0, only-on-head 1, compare-error 0
**Not clean under the rule**: see the rows below and compare-failures.txt

| file | base p/f/e/s | head p/f/e/s | verdict | tests | note |
|---|---|---|---|---|---|
| test-kit303-legacy-da-adjustment.R | 0/0/0/0 absent | 49/0/0/0 ok | only-on-head |  |  |
| test-prot-ruv-factors-in-model.R | 312/0/0/0 ok | 309/3/0/0 failed | new-failure | new-failure: an object without the declaration is tested exactly as today; counts: an object without the declaration is tested exactly as today (passed 7 -> 4, skipped 0 -> 0) |  |

**Run outcome: success** (every head file ran to completion; failing expectations, if any, are in the tables)
