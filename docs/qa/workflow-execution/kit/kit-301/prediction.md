# KIT-301 C* inc read: prediction (written and committed before read-inc.py is run)

Script: `read-inc.py` (commit before this file). Inputs: `input-sha256.txt` (the 64 part-A row files of kit-210/rows).

**Prediction.** In every unit (cell, mask) where C7, C6 and S all have an `inc`-stratum value with at least 100 paired
replicates, the mean Cstar of C7 is within 0.005 of the mean Cstar of C6 and within 0.005 of the mean Cstar of S (S on
C7's feature set). Basis: C6 and C7 differ only in the fill of the direction step; the counted `all`-stratum table
(`results/cells.tsv`) shows C7 within 0.0005 of C6 and within 0.006 of S.

**Decision.** If a unit falls outside, report it as found; the remedy is the owner's choice (VAL-484) and does not change.
The counted figure remains `results/cells.tsv` Cstar, stratum `all`; this read is a descriptive secondary.
