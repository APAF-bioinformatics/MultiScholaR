# Cox normalisation test: outcome

Declared post hoc diagnostic (VAL-651 (2)); replaces no KIT-296 number. Package code = counted run commit 1e223c96b plus harness-only commits on branch `cox-norm-test-run` (final 34e5bd1b1). Results: run 47562292400 (attempt 2), repeated unchanged by attempts 3 and 4.

## Lifecycle
The N2 cell's analysis record shows `norm_method = none`, provenance `user_set` (control: `cyclicloess`, `default`). The forced input reached the proteomics input. The control's pre-RUV matrix hash is a3f3cc82...60c2, as in the counted run.

## Results (cox-full, RUV none, H - L)
| Measure | Prediction (none) | Control, cyclic loess | Normalisation none |
|---|---|---|---|
| Human mean error | -0.15 to +0.05 | -0.476 (reproduced) | **-0.495** |
| E. coli mean error | -0.05 to +0.20 | -0.358 (reproduced) | -0.340 |
| Gap E. coli minus human | 1.65 to 1.80 | 1.70 | 1.74 |
| Unchanged features called | under 25 % | 70.9 % | **77.0 %** |
| FDP | under 0.25 | 0.504 | **0.524** |
| Recall at precision 0.95 | reached, 75 % or more | not reached | reached at 26.4 % (428 called); at 0.98: 19.5 % |

## Verdict: refuted
The human bias with normalisation off is -0.495, below the refutation line of -0.30, and every other prediction fails. Switching cyclic loess off does not remove the shift (it moves it by -0.02). The cyclic-loess explanation of the -0.476 is not supported; the shift is in the frame of the deposited MaxLFQ values after import and filters, or in the truth frame. Per the investigation's own rule, import, truth frame and the deposit are reopened. No change to the default follows from this test.

## Pre-normalisation aggregate: not obtained
Attempts 2 to 4 returned no value. The matrix of the pre-normalisation state was written, but its feature ids do not match the DA feature ids (0 of 5011 matched by id), so the scorer could not attach species. The VAL-54 budget (three re-sends) is spent. The N2 cell's own human error (-0.495) is the nearest measure: with normalisation none nothing between that state and DA moves a sample, so the pre-normalisation human mean would be expected to equal it (the prediction was within 0.02); this is not measured.

## IonStar negative control
Not run (cost: a second unit would not fit the 4 core-h ceiling together with the VAL-54 re-sends).

## Spend
About 57.5 job-minutes = 3.8 core-h of 4 (spend.tsv).
