# KIT-303 predictions and reading rules (committed before any stage 1 read)

Ticket `tickets/kit/KIT-303.md` revision 1.3 (not tracked in git). Measurement bound to package commit
`772ef79b8` (staging); this branch `kit-303` is cut from `origin/v0.9-staging` at `0f50bf38f` (ledger rows only
after `772ef79b8`). The values below were fixed in the ticket before this file; blindness: the five cells P0, P1,
P2, L2, M2 of the KIT-210 rows were read by the ticket's writer and the plan auditor (P-1b and P-1 values for them
are shown, not predicted); no row of any other shape and no value of KIT-124's committed tables has been read by the
person running stage 1.

## Formula (unmoderated, k = 2 unless stated; d = observed cells minus model rank)

Null rate at p < 0.05 after RUV removed k factors and the test ignores it: `P(|t(d-k)| > q(t(d), 0.975) sqrt((d-k)/d))`.
Moderated values (auditor's quadrature under the generator's variance prior, limma moment prior): P0 0.0808,
P1 0.1155, P2 0.1949, L2 0.0806, M2 0.0917 (shown, already read); P3 0.0685, P4 0.0554 (unmoderated; moderated within
0.001), L1 0.0539, M1 0.0513. B2 = RSS(S)/RSS(O) at `none`: `(d-k)/d x (1 - k/p)`, p = features per corrected assay.

## Stage 1, KIT-210 rows (`rows/a-*.tsv.gz`, part A, variant base, mask `none`, `fset == C3`)

- **P-1 (null rate of S at `none`, stratum `filt`):** P3 0.0685, P4 0.0554, L1 0.0539, M1 0.0513, P0lo 0.0808,
  P0hi 0.0808. Only P3 is a new discriminating shape; P0lo, P0hi, P4, L1, M1 are consistency checks (within 0.008 of
  nominal whether or not the mechanism is real; P0lo/P0hi equal P0 by level invariance). Pass within 0.004; between
  0.004 and 0.008 reported, explanation re-opened with the owner, table still produced; above 0.008 in P3 only: the
  mechanism is incomplete (stop). Reported only: P0r, P5, M1b, L1b, P4b.
- **P-1b (B2 of S at `none`, stratum `all`):** P3 0.8664, P4 0.9552, L1 0.9600, P0lo 0.7995, P0hi 0.7995, each within
  0.004 (pass); P4b 0.9103 and L1b 0.9600 within 0.010. Between 0.004 and 0.010 (0.010 and 0.020 for P4b, L1b):
  reported, explanation re-opened; above that: stop. Reported only: P0r, P5, M1, M1b. The five read cells (shown, not
  predicted): P0 0.7995, P1 0.6664, P2 0.4997, L2 0.7936, M2 0.7400.
- **P-2:** the S null rate at `none` is non-increasing in d over P0, P1, P2, P3, P4, L1, L2, M1, M2, P0lo, P0hi
  (equal-d cells P0, L2, P0lo, P0hi unordered). Batch cells, P0r, P5 excluded. d: P0 10, P1 6, P2 4, P3 15, P4 45,
  L1 62, L2 10, M1 176, M2 8, P0lo 10, P0hi 10 (k = 2).
- Reported without prediction: the stratum decomposition per cell and mask (share of the rise of S over S0 in the
  `rd_eq` stratum).

## Stage 1, KIT-124 committed cell tables (`scored/final-20261118/s{1,2,4}/k124-cells.tsv`, subset `full`)

- **P-K**, cells C0, C1, C2, C4, C7, S1, S2, S4 only (rho 0, no duplicates; C3 no factor, C5 rho 0.3, C6 duplicates
  excluded), judged on point estimates with `null05_se` reported beside them (no interval rule):
  (1) `null05`(arm 10) - `null05`(arm 8) > 0 in every such cell with mean_k(arm 8) >= 1; in the S2 (limpa) tables
  also at least half the formula excess at the cell's d and round(mean_k) (d: C0, C2, C4, S2, S4 10; C1 22; C7 15;
  S1 4; formula at k = 1: 0.0637, 0.0556, 0.0586, 0.0955 over nominal; S4 at k = 3: 0.1046); in the S1 and S4
  simulators (25 % missing) sign only. (2) `null05`(arm 3) - `null05`(arm 8) > 0 in the S2 cells with mean_k >= 1
  (sign only). (3) |`null05`(arm 8) - `null05`(arm 2)| <= 0.015 in the restricted cells.

## Stage 1, code reads

- Limpa read (VAL-489 (3)): confirmed if `dpcDE` on the corrected EList returns the nominal residual df with no
  allowance for k (expected); not confirmed if df is already lowered for imputed values (then P-L is withdrawn).
- Callers grep and whether the proteomics args of `R/func_prot_s4_norm_methods.R:247-249` reach the DA object.

## Stage 2 predictions (committed now for the record; judged after the counted scoring)

P-3 (T0 on C7 and O, strata d' >= 1, per-feature recorded priors; O with k = 0 gives near nominal; within 0.03 at 400+
features per stratum; rd_eq reported only), P-4 (Td exceeds Ta1 by >= 0.010 on null05 in P0, P1, P2; moderated Td
0.075, 0.097, 0.134 against Ta1 0.050), P-5 (Ta1 calibrated against the oracle where precision allows; if it fails
on the incomplete strata the table shows (a1) alone and (a1)+(d1)), P-6 (Ta1 loses power against T0; loss against the
oracle reported), P-7 (Tb on `none` within +0.010 of the oracle in P0, P1, P2, P3, L2, M2; no prediction under
missingness), P-8 (null01 reported; moderated: P0 0.021, P1 0.036, P2 0.077, L2 0.021, M2 0.025; P3 0.017, P4 0.012,
L1 0.011, M1 0.010), P-L (limpa cells C0, C2, C4, C1, C7, S1, S4 of S2, true k: `null05`(T0-limpa) - `null05`(Ta1-limpa)
within 0.010 of 0.014, 0.014, 0.014, 0.006, 0.009, 0.046, 0.055 respectively; Ta1-limpa within 0.010 of arm 2;
conditional on the code read).

## Stop rules

L-1 failing is a stop (the instrument must reproduce KIT-210's committed rows exactly at `none` and `vd10` for S, O,
N); P-1 above 0.008 in P3, or P-1b above 0.010 (0.020 for P4b, L1b); a request over 1.53 times its plan; the running
total reaching 100 core-hours (stages 1 to 3: 54.7 expected, 99.7 ceiling); the limpa re-cost above 10.0 core-hours.
VAL-54: a mechanics defect with no result may be fixed and re-sent at most 3 times; a result keeps one correction.
