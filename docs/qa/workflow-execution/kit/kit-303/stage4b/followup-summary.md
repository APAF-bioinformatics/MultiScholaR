### Tests (head): 11 files; passed 1950, failed 199, errors 0, skipped 1; ok 9, failed 2, timeout 0, crashed 0

### Tests (base): 11 files; passed 1860, failed 196, errors 0, skipped 1; ok 7, failed 1, timeout 0, crashed 0, absent 3

### Base versus head: same 7, new-failure 1, message-changed 0, count-changed 0, fixed 0, only-on-head 3, compare-error 0
**Not clean under the rule**: see the rows below and compare-failures.txt

| file | base p/f/e/s | head p/f/e/s | verdict | tests | note |
|---|---|---|---|---|---|
| test-kit303-entry-points.R | 0/0/0/0 absent | 12/0/0/0 ok | only-on-head |  |  |
| test-kit303-applied-k-record.R | 0/0/0/0 absent | 28/0/0/0 ok | only-on-head |  |  |
| test-kit303-legacy-da-adjustment.R | 0/0/0/0 absent | 53/0/0/0 ok | only-on-head |  |  |
| test-prot-ruv-factors-in-model.R | 312/0/0/0 ok | 309/3/0/0 failed | new-failure | new-failure: an object without the declaration is tested exactly as today; counts: an object without the declaration is tested exactly as today (passed 7 -> 4, skipped 0 -> 0) |  |

**Run outcome: success** (every head file ran to completion; failing expectations, if any, are in the tables)
