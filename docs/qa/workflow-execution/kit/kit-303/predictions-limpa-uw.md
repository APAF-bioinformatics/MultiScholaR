# KIT-303 limpa unit-weights check: predictions (committed before the script; NOT sent: released by the coordinator after the owner decides on limpa's correction mode)

Source: the result audit (RESULT-KIT-303-20261202, section 5), "the same cells with unit weights". Question: is T0's excess beyond the
degrees-of-freedom formula (observed C0 0.0754 against 0.0637; S1 0.139 against 0.0955; S4 0.154 against 0.1046) caused by the weights,
i.e. the correction is unweighted (Y - W alpha on E) while `dpcDE` fits with DPC precision weights and a trend (inferred, untested)?

Design: the same cells and runs as the counted limpa run (C0, C2, C4, C1, C7, S1, S4; 230 runs each; seeds 100000 + 10000 index + run; the true k
and 50 true-null controls). The test is today's pipeline with the weighted `limpa::dpcDE` fit replaced by an unweighted `limma::lmFit` of the same
E and design (the same `convertDpcDAToStandardFormat`, trend and robust eBayes); arms A2u (true factors in the model: the ceiling), T0u (the
corrected EList), Ta1u (df and variance by k), Tbu (W as covariates). Budget: ceiling 8.0 core-hours (expected about 5.2: 2 requests x 0.87 set-up +
about 3.5 compute); stop at 8.0; VAL-54 as ruled; the lifecycle is the first request's seeds 1 to 3 only if the coordinator asks.

Predictions (made now, before any unit-weights data exist; mechanism inferred, not shown):
- **P-UW1.** T0u null05 is within 0.010 of the unmoderated formula at the cell's d and k: C0, C2, C4 0.0637; C1 0.0556; C7 0.0586; S1 0.0955;
  S4 0.1046 (the formula that the weighted T0 exceeds by 0.011, 0.017, 0.015, 0.005, 0.007, 0.043, 0.050).
- **P-UW2.** Ta1u null05 is within 0.010 of A2u (the ceiling) in all 7 cells.
- **P-UW3.** Tbu null05 is within 0.010 of A2u in all 7 cells.
- **Verdict rule (fixed now).** "The weights explain the excess beyond the formula" if P-UW1 holds in at least 6 of 7 cells and T0u is lower than the
  counted weighted T0 by at least 0.008 in each of C0, C2, C4, S1, S4. If T0u stays within 0.005 of the weighted T0 in those cells the weights are not
  the cause (the candidate is refuted) and the cause stays open. Anything between is reported as not determined. No threshold is changed afterwards.
