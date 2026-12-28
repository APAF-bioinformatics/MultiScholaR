# Which runs form a "replicate group" in the DIA peptide Replicate Filter: what is measured (D13)

Written before any counted run. No package code is changed (R/ = e69c8b7a84b71e95be390673223f4f308355b40c).

Arms, per data set: replicate column `replicates` (today's default) or `group`, each at "Min Groups Required" 2 (the
default; main result) and 1 (supplementary: both intensity filters, the only setting at which a protein found in one
condition can survive them). All other settings are the package's defaults; no RUV correction (the default); BH adjusted
p below 0.05, no fold change threshold (the paper's).

Data:
1. p15 of PXD055981 (the paper's Figure 4 DIA set; 4 mixes x 4 runs, 6 comparisons), prepared by KIT-160's prepare.R.
   Instrument check: the `replicates`, 2-group arm against the paper run's tested and significant counts (run
   49883851864, option none). A difference is reported, not tuned away.
2. Simulation: KIT-124's peptide-level DIA generator (sim/s2_limpa.R `simulateData`, on limpa::simProteinDataSet),
   cells S13 (3 against 3) and C3 (6 against 6): 1,000 proteins of 4 peptides, 200 changed by 1 log2 unit (100 up, 100
   down), 25% of values missing, more often at low intensity, no unwanted factor. One addition: 40 of the 800 unchanged
   proteins are made present in one condition only (20 per condition). They count as neither changed nor unchanged.
   50 data sets per size, 100 in all, each analysed in the 4 arms = 400 analyses. Seeds 71300000 + 1000 * n + run.

Reported: peptides and proteins removed by the step; proteins at the end of QC; proteins lost that were in one condition
only; tested, significant, gained, lost; largest changes among proteins tested in both. In the simulation: power (called
in the right direction / all 200 changed proteins, lost ones counted as missed), false discovery proportion (called
unchanged / called), share of unchanged proteins with p < 0.05, and that share among unchanged proteins that only
`group` keeps (the direct test of whether looking at the condition labels biases the test).
