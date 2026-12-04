# KIT-312 section 6 probe: outcome (counts only)

Request `k312-probe-seqc-1-24d7d996`, run 47306268254, package commit 24d7d996. The 23 ratio-1 ERCC identifiers of the pinned ExFold table were given as the supplied list to the import state of the six SEQC sites, through the protected expression filter and the RUV design `supplied_controls`. Predictions: `../predictions.md` (a2fc6d9f6, committed before any probe file). Not a counted run and not a KIT-295 result.

**Prediction met at all six sites.** Per site (AGR, BGI, CNL, COH, MAY, NVS): present at import 23, constant or all-zero at import 0, predicted reach 23; observed `ruv_control_count` 23 (grid count 23), 0 unmatched at RUV.

| | AGR | BGI | CNL | COH | MAY | NVS |
|---|---|---|---|---|---|---|
| kept by the unprotected filter (base) | 18 | 16 | 17 | 16 | 18 | 18 |
| kept by exemption | 5 | 7 | 6 | 7 | 5 | 5 |
| reaching RUV | 23 | 23 | 23 | 23 | 23 | 23 |

The base figures equal the VAL-546 post-filter counts. Exit 0 in 626 s; verdict `met` at every site.

**Lifecycle:** run 47304323160 (re-send 1 of 3 after the instrument defect of run 47300923886, a checks-table initialisation error in `lifecycle.R`): all 32 checks true.

**Spend (job minutes x 4 / 60):** lifecycle run 1 (defect) 0.71, lifecycle run 2 0.55, probe 1.38; total 2.64 core-hours against the cap of 40.
