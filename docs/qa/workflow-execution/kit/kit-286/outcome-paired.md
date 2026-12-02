# KIT-286 paired check of the correlation-step repair: outcome (run 46773259974, request kit286-paired-b8c0cf0c, kit-286 b8c0cf0c), scored under the M-03 rule of 3ebf9827

One job, one CPU (AMD EPYC 7763), arm A (head, repair present) then arm B (same tree, `R/utils_workflow_dia_products.R` from e74b90f5, repair absent; installed into a second library).

1. Required: arm-check shows "ARM A short_staging TRUE" and "ARM B short_staging FALSE" (A loads /opt/R/4.6.1/lib/R/library/MultiScholaR, B loads the second library; both version 0.9.0); both arms
   exit 0 and completed 14 of 14 steps (1,731 s and 1,730 s); every `counts_sha256` and `page_hash_sha256` at every step is equal between the arms and to J1's V4 DIA record. Held.
2. Correlation step (step 14): A 10.45 s, B 10.73 s; A minus B = -0.28 s (-2.6 percent), within 10 percent. Every other step differs between -2.9 and +4.2 percent (step 13,
   the RUV: 748.4 against 750.4 s). The repair has no measurable cost on this CPU. Held.
3. Peak: correlation step 0.336 GiB in both arms; the largest step difference is 0.080 GiB at the precursor rollup (1.088 against 1.168, 7 percent, B higher) and 0.059 GiB at
   the intensity filter (0.731 against 0.790, 7.5 percent, B higher): within the larger of 10 percent and 0.05 GiB. Held.

Limit stated before the result: arm B's step processes load its library by inheritance of `R_LIBS` through `sudo -E systemd-run --scope` (INFERRED); no step output tells the
libraries apart. The result rests on that inheritance plus the direct arm check.

CK-04: CLOSED. Cost: plan 0.63 + scripts 71.28 + results 0.48 = 72.4 job-minutes = 4.83 core-hours; expected about 70, ceiling 6 core-hours (90 job-minutes): within.
Records: `paired/` (both arms' chain-steps, stores, env, arm-check, cpu).
