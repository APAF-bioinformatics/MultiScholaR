# KIT-301: wording for the owner (FINAL, approved by the owner on 2026-12-02: "yes")

Three texts, approved as written on 2026-12-02. Each has a one-line note on what it tells the user. The code (log line, refusal message) and NEWS carry exactly these words.

## 1. Log line (lipidomics and metabolomics, when values are missing)

> Some values are missing in this data set. The correction fills each missing value with a prediction from the other measurements only to work out the unwanted variation; the corrected table keeps these values missing.

Tells the user that missing values are not zeroed, that the fill is used only to estimate the unwanted variation, and that the corrected table still shows them as missing.

## 2. Refusal message (when the data set is too small for the fill)

> The correction for unwanted variation needs at least {n} samples and {n} measured features when some values are missing; this data set has {s} samples and {f} measured features: too few {samples or features}. Use a larger data set, or run without the correction.

Tells the user why the correction was refused, which number is too small, and what to do. {n} is 5 for proteomics and peptides, and the number of components set for lipidomics and metabolomics (2 unless the object stores another).

## 3. NEWS entry (under the one unreleased heading)

> Correction for unwanted variation (RUV) with missing values: when some values are missing, the correction now works out the unwanted variation from a version of the table in which each missing value is replaced by a prediction made from the measured values, and the corrected table keeps these values missing. Before, missing values were treated as zero at that step, which distorted the estimate on log-scaled abundances. With missing values the proteomics correction now needs at least 5 samples and refuses smaller data sets with a message. Tables without missing values give the same result as before. Tested on simulated data only.

Tells scientists what changed, what did not (complete tables), the new minimum size, and that the evidence is simulated.

## Facts the owner may want next to the words

- On incomplete features the new correction removes about the same part of a planted group effect as the shipped one (median 0.010 both; never materially worse); it does not repair that loss.
- About 5.5 minutes per correction at 8,000 proteins by 256 samples with 2 % missing (the new step runs on one core).
