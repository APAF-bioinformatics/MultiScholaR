### Tests (head): 93 files; passed 14103, failed 527, errors 6, skipped 101; ok 78, failed 15, timeout 0, crashed 0

### Tests (base): 93 files; passed 14106, failed 524, errors 6, skipped 101; ok 79, failed 14, timeout 0, crashed 0

### Base versus head: same 91, new-failure 1, message-changed 1, count-changed 0, fixed 0, only-on-head 0, compare-error 0
**Not clean under the rule**: see the rows below and compare-failures.txt

| file | base p/f/e/s | head p/f/e/s | verdict | tests | note |
|---|---|---|---|---|---|
| test-gui-entry-proteomics.R | 79/114/0/0 failed | 79/114/0/0 failed | message-changed | message-changed: KIT-101 entry lane prot_dia: DIA-NN, the DIA route, with enrichment through the doubles; message-changed: KIT-101 entry lane prot_tmt: Proteome Discoverer TMT, the protein route; message-changed: KIT-101 entry lane prot_lfq: MaxQuant LFQ, the protein route; message-changed: KIT-101 entry lane prot_lfq_fragpipe: FragPipe LFQ, the protein route |  |
| test-prot-ruv-factors-in-model.R | 312/0/0/0 ok | 309/3/0/0 failed | new-failure | new-failure: an object without the declaration is tested exactly as today; counts: an object without the declaration is tested exactly as today (passed 7 -> 4, skipped 0 -> 0) |  |

### R CMD check, base versus head
```
base: ERRORs 0, WARNINGs 3, NOTEs 3 (check exit 0)
head: ERRORs 0, WARNINGs 3, NOTEs 3 (check exit 0)
findings identical on both: 6; only on head: 0; only on base: 0

== only on head (new)
none

== only on base (gone)
none
```

**Run outcome: success** (every head file ran to completion; failing expectations, if any, are in the tables)
