# KIT-304 commit 2: the figures of items 14 and 16 and their sources (KIT-303 stage 3, kit-303 branch at docs/qa/workflow-execution/kit/kit-303/stage3/)

Item 14 (classic proteomics legacy tooltip), arm Ta1 = the (a1) test, from `cells303.tsv` / `DECISION-TABLE.md`:
- "5.0, 5.0 or 5.1 in 100 proteins that truly did not differ had a p-value below 0.05" (2 factors removed, 12, 8, 6 samples): Ta1 null05 at mask none, cells P0 0.050, P1 0.050, P2 0.051.
- "5.1 to 5.2 in 100 of the proteins this approach reported were not truly different, against 5.1 to 5.2 in 100 for the recommended approach": Ta1 FDP at none, P0 0.051, P1 0.051, P2 0.052; Tb (the declared test, the recommended approach) FDP at none 0.051, 0.051, 0.052.
- "6.0 to 6.2 in 100 ... with 25% of the values missing (more often the low ones)": Ta1 null05 at vd25, P0 0.061, P1 0.062, P2 0.060.
- The "6.2 in 100 against 5" of the VAL-496 sentence is the recommended approach's, KIT-124 S1 S6 arm 7, unchanged.
Item 16 (limpa correction mode), from `limpa-PL303.tsv` (230 runs per cell), arm Ta1 and the ceiling (true factor in the model):
- "5.4 to 9.1 in 100": Ta1 null_p05 over cells C0 0.061, C1 0.054, C2 0.066, C4 0.065, C7 0.056, S1 0.088, S4 0.091 (min C1, max S4).
- "4.8 to 4.9 in 100 with the true unwanted factor in the test": the ceiling column of the stage-3 limpa table (A2, the true factor in the model; C0 0.048, C1 0.049, C2 0.048, C4 0.049, C7 0.048, S1 0.048, S4 0.049).

Sentences changed beyond the figures (flagged: they go back to the owner under VAL-511):
1. Item 14: "The test now allows for the factors that were removed." (added). The 25 %-missing clause "37 in 100 ... had no degrees of freedom left" no longer has a figure (the (a1) test lists such features as not tested): now "6.0 to 6.2 in 100 proteins that truly did not differ had a p-value below 0.05 (5 are expected); proteins left with no degrees of freedom after the removal are listed as not tested." The half-missing clause (9.9 against 6.2, KIT-124 S1 S6 arm 3, route before KIT-301/303) has no post-KIT-303 counterpart in the table and is removed; the recommended approach's 6.2 in 100 stays in the VAL-496 sentence.
2. Item 16: "The earlier test did not count the degrees of freedom the removal used up." is no longer true; now "The test now allows for the degrees of freedom the removal used up, which reduces the excess of false positives but does not remove it." The figures sentence now quotes the null rate at p < 0.05 (5.4 to 9.1 in 100) in place of the earlier false discovery proportions (8 to 47 in 100), as stage 3 reports the null rate for limpa.
Not changed (structured figures of the legacy rows: `fdp`, `power`, `note`, `source` of the panel table: 0.389 classic, 0.435/0.466 limpa) are KIT-124's and are still the pre-KIT-303 route's: for the owner.
