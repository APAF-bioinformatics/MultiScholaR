# KIT-303 scorer proof: predictions (committed before the send)

Request `k303-scorer-proof` runs `score-k303.R` twice from the package root: `--selftest` on planted data, and the scorer on the lifecycle
rows (`lifecycle/rows/`, seeds 1 to 3 of P0, P2, L2, M2, L1, M1; limpa C0, C2, S1). Predicted outcome: the self-test passes 6 of 6 (a planted
0.04 null contrast is "serious", a 0.001 shift "no material effect", a 0.012 shift "material", a 0.15 power loss "serious", a 0.03 loss
"material", FDP determinable at sd 0.03 and R = 200); the scorer on the lifecycle rows exits 0 and writes `cells303.tsv`,
`decision-table303.tsv`, `predictions-judged303.tsv`, `P3-at-none303.tsv`, `limpa-PL303.tsv`, `limpa-PL2-303.tsv`; at R = 3 the classes are mostly "not
determined" or "no data" and the verdicts carry no meaning (mechanics only). A defect with no result is an instrument defect (VAL-54, at most 3 sends).
Known limitation recorded now: `sim-k303.R` records the fitted priors by bin of d' but not the null rate by bin, so P-3 is judged at mask `none`
only (one bin) and not under missingness; the stratum rows (`rd_gt`, `rd_eq`) give null rates per stratum, reported without a prediction.
