# memcheck-0.9.2

Question: has peak memory regressed since the 0.9.1 tag? Relative only: `memcheck.R` runs on the 0.9.1 tree and on a staging tree, on the same runner type, on generated data. Not protocol v1.9: no managed slice, no worker, no GUI; not counted evidence. A ratio above 1.02 (head over base) is a regression signal, mirroring the protocol's tolerance.

Recorded deviation (accepted by the coordinator): one process per omic (lipid, metab, dia), with the high-water mark (VmHWM after `clear_refs`) reset before each step, applied identically on base and head, instead of a fresh process per step.

Usage: `Rscript docs/qa/workflow-execution/kit/memcheck-092/memcheck.R <lipid|metab|dia|lifecycle> <small|large> <out dir>`.
