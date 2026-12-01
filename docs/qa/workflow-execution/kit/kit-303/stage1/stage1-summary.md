# KIT-303 stage 1 summary (reads of committed files; scripts and predictions committed first: 2a032737d, 7aa31e9ed, f601a55d6)

Outputs: `read-rows.tsv`, `read-p2.txt`, `read-strata.tsv`, `read-kit124.tsv`, `limpa-and-callers-read.md`.

- **P-1 (null rate of S at `none`):** P3 0.06877 against predicted 0.0685 (diff +0.0003): PASS (the one discriminating new
  shape). P0lo 0.08153, P0hi 0.08189 against 0.0808 (diffs +0.0007, +0.0011): pass (consistency, level invariance
  holds). P4 0.05602 against 0.0554: pass. **L1 0.06668 against 0.0539 (+0.0128) and M1 0.08383 against 0.0513
  (+0.0325): outside the 0.008 band**; these are consistency checks in the committed rule (not a stop), but they show
  an excess that the degrees-of-freedom formula does not explain in the two designs with many runs and few features
  (L1: 64 runs, 250 features per assay; M1: 180 runs, 150 features). P-1b is on target in the same cells (L1 0.95898, M1
  not predicted), so the variance deflation is as predicted and the extra inflation is not in the residual sum of squares:
  open, reported.
- **P-1b (B2 of S at `none`):** P3 0.86629 (0.8664), P4 0.95511 (0.9552), L1 0.95898 (0.9600), P0lo 0.79967, P0hi
  0.79905 (0.7995), P4b 0.91018 (0.9103), L1b 0.95922 (0.9600): all PASS (within 0.004; P4b, L1b within 0.010).
  Reported only: P0r 0.7991, P5 1.0073, M1 0.9743 (formula 0.9755), M1b 0.8113 (formula 0.8233).
- **P-2:** FAILS as stated. Non-increasing in d holds from d = 4 to d = 45 (P2, P1, M2, P0, L2, P0lo, P0hi, P3, P4) but L1
  (d = 62, 0.0667) and M1 (d = 176, 0.0838) are above P4 and above all smaller-d cells below d = 10. Same cause as above.
- **P-K (KIT-124, subset full):** (1) PASS in all restricted cells with mean_k >= 1 (S2 cells also at least half the
  formula excess; S2 cell S1 not applicable, mean_k 0.998 rounds below 1); (2) PASS in the S2 cells (arm 3 above arm 8);
  (3) arm 8 within 0.015 of arm 2 in 22 of 24 cells; **FAILS in S2 cell S4 (0.0176) and S4-simulator cell S4 (-0.0157)**
  (three factors at strength 1: the estimated k, 2.63 and 1.93, is below the planted 3), reported as found.
- **Limpa read:** CONFIRMED (no allowance for k in `dpcDE`'s df); one reading question on P-L's withdrawal clause
  (limpa-and-callers-read.md item 3). Callers and the args question: partly settled, remaining items named there.
- **Stratum decomposition (reported only, my definition: share of the rise of S over S0 in null rate and FDP carried by
  the `rd_eq` stratum, weighted by tested features):** the rise is mostly NOT in `rd_eq` in P0, P3, L2, M2 (null-rate share
  0.09 to 0.57, FDP share 0.06 to 0.16 at vd10 and vd25) and larger in P1 (0.31 at vd25) and P2 (0.79 null, 0.27 FDP at
  vd25). The auditor's figures (16, 32, 80, 21, 31 %) used a different weighting; this definition is in `read-rows.py`.
  Not compared further.
