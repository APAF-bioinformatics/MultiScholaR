# KIT-210 L1: predictions written before the send (2026-12-01; bound commit ad88a713cb04bef48e0420545be1073eec48d042)

Written before any L1 request is copied to `requests/`. A verdict not listed here, or against its prediction, stops L1
(the coordinator's rule); a mechanics defect is fixed under VAL-54 only after this file is amended first.

| Request | Predicted outcome |
|---|---|
| k210-l1-1 (proteomics part A with the E7 fault; D5 cells; run-aligned masks) | every script exits 0; every unit completed or a classed refusal; E7 (route refusal, guard refusal, forced crash) recorded with classes and the job continues; E1', E2' (C3, C4a, C7), E3' (C6), E4' , E4'' (C4b, C3 = C4b), E6, E8, G1 pass; G2: every candidate completes |
| k210-l1-2 (lipid/metab part A; sensitivity; part B) | as l1-1; E2', E3', E4''_none pass exactly on lipid/metab (levels restored for every arm); part B statuses are ok, none (k = 0) or classed refusals (KIT-190, KIT-242 notices), reported only |
| k210-l1-3 (E1 proteomics; E1''; E10) | E1 passes on every proteomics cell (50 columns identical); E1'' passes; E10 is predicted to report differences on the proteomics filter counts (KIT-280 rule B) and on B, C*, A1 and the DA columns; this is a finding, not a failure of the instrument |
| k210-l1-4 (E1 lipid/metab and the sensitivity panel) | E1 passes (candidates off keep KIT-185's post-processing exactly) |
| k210-l1-5 (E1 part B) | E1 passes on part B (legacy and declared comparators as KIT-185) |
| k210-l1-6 (E1 D5 cells and run-aligned masks) | E1 passes |
| k210-l1-7 (scorer scale test) | completes; rows, seconds and peak memory recorded |
| E10 on lipid/metab (in l1-3) | filter counts differ from KIT-185's where a feature has fewer than two values in every group (KIT-217) at high missingness; the DA columns differ (levels, KIT-224); B, C*, A1 may differ in the last printed digits |
| Timing | every script finishes inside its timeout, that is under 1.5 times its plan; a script over 1.53 times its plan is reported as a G3 matter |

Every outcome not listed (a failed E1, E1', E1'', E2', E3', E4', E4'', E6, E7, E8 or G1, a candidate that does not complete,
a timeout) is unpredicted: stop and hand back. Known stale comment: `sim-k210.R:1237` still says "up to a constant per
feature (R3)"; the code compares exactly (left alone, so the bound script hash does not move).
