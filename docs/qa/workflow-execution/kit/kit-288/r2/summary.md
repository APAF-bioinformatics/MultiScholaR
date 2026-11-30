### Tests (head): 29 files; passed 8152, failed 672, errors 0, skipped 45; ok 21, failed 8, timeout 0, crashed 0

### Tests (base): 29 files; passed 8131, failed 693, errors 0, skipped 45; ok 20, failed 9, timeout 0, crashed 0

### Base versus head: same 26, new-failure 0, message-changed 2, count-changed 0, fixed 1, only-on-head 0, compare-error 0
**Not clean under the rule**: see the rows below and compare-failures.txt

| file | base p/f/e/s | head p/f/e/s | verdict | tests | note |
|---|---|---|---|---|---|
| test-trx-publication.R | 96/87/0/0 failed | 101/82/0/0 failed | message-changed | message-changed: KIT-093: the renderers return figures with their data, write no files, label FDR (BH) and keep zero-count bars; fixed: KIT-288 N1: the display columns are the two annotation columns, without GeneID; fixed: KIT-288 N2: every display column is a column of the annotation; fixed: KIT-288 N4: the widget's own column list names only columns of its table; counts: KIT-093: the renderers r |  |
| test-kit289-failure-notice-hints.R | 10/16/0/0 failed | 26/0/0/0 ok | fixed | fixed: KIT-289 N1: the normalisation notice shows the hint lines; fixed: KIT-289 N2: the correlation notice shows the hint lines; fixed: KIT-289 N3: the covariates notice and its summary box show the hint lines; fixed: KIT-289 N4: the removed-files sentence stays on the first line and the hint lines follow; fixed: KIT-289 N6: an error raised with a parent also carries the 'Caused by' lines, as the |  |
| test-gui-entry-transcriptomics.R | 16/13/0/0 failed | 16/13/0/0 failed | message-changed | message-changed: KIT-101 entry lane trx_screen: the KIT-040 count corpus, 12 samples, 300 genes |  |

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
