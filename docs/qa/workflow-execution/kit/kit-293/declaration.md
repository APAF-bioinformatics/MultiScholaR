# KIT-293 declaration (committed alone, before any counted request; ticket r1.2, 9.5)

Written 2026-12-01 after B0 (run 46567394563), the auditor's B0 read (AUDIT-KIT-293-plan-20261201, "B0 read", B0-01 to B0-06) and the coordinator's rulings on it.
Ticket r1.2: `tickets/kit/KIT-293.md` SHA-256 e547914b9caa08f640420ae17ce7480201101ed72a253ccabef17e91cedb4b01 (the file is not tracked; the rules are frozen in the hashed
scorer's header and functions).

## Binding

- Package commit of every counted request: **the commit that adds this file** (named in `runs.tsv`). Its tree = staging 0a7391fb9 + KIT-188's harness commit
  `f1cc201a09dd213fb700cb3c81b6ef8c3c0a5f64` (merge eb3435456) + KIT-293's scripts + KIT-292's records path-copied from
  `8bb38bf9567f915512637561484f505e0f90c719` (`git checkout 8bb38bf9 -- docs/qa/workflow-execution/kit/kit-292`, commit 3753990bc). `tools_ref` is empty (the package commit's tree holds the library tooling).
- B0's commit was 5e2ad27f4e8de77700e2449dad987f9224d6a64f. `git diff 5e2ad27f <3753990bc> -- R DESCRIPTION NAMESPACE packaging tests` is **empty** (checked 2026-12-01), so B0's evidence carries to the counted commit.
- SHA-256: `sim-k293.R` e5fda9c3547c06aebbfa6984195abe27e4ae8799bb4b7b931f99ba29c858da9a; `score-k293.R` b212d865574e74ebb67e413b09af676b7aeda94b3de1d3ab3b2e0ba445924971;
  `parse-check.R` ec0ffd09fda9cff0837734da90a80a83288b04ba35bf8950825ced56cc6e55a3; KIT-188 `sim-k188.R` b569d1c69b6b20e4d168ee7884d35e490e613396b8a2e4b847bd2dcbb1aa7a17,
  `score-k188.R` ae666088981fb8c944c7c41cb32183f4546e4858b5f3f207e4a20ecec0acbe64; KIT-292 `sim-k292.R` 2b24d4c13413777a68d878e8426dc56db69d395a7960bbac70c40f8a7a092d61,
  `score-k292.R` 9e9229f29f89dee0b6ba790b49f5a90356c355c82a32c48b9b3f9cf48b22c9bd, `parse-check.R` 787aaa48dedcfd8ead9736e7e0edd5203633684d7bf1b0040dc05aa202dee83c.
  The SHA-256 of every KIT-292 row file is in `kit-293/kit-292-rows.sha256` (47 files).
- Diff of `sim-k293.R` from `sim-k292.R`: the file header lists D1 to D8; `generate()` differs from `sim-k188.R:192-337` only at 2 lines tagged `# D1` and 10 lines tagged `# D3` (X7', held by the parse step of B0 and of every counted request).

## Post-B0 structural changes (each dated 2026-12-01; no estimand, edge, rule, R or comparison moves; none made to obtain a pass)

1. **B0-01.** B0's ID-I count was 20 against 18 predicted: a prediction-count error (the q2 unit holds A0 and I, so the generic ID-I also fires there; same identity, same tolerance, all pass). Decided before this declaration; not a verdict.
2. **B0-02.** In the counted jobs ID-I and ID-I_Q2 run on **1 data set** per L design and per variant (the first data set of the request; `K293_IDI_SETS` = 1). S0 stays on data sets 1 to 5. B0 showed the identities at every L design (20 rows) and every variant (18 rows), about 1e-14.
3. **B0-03.** Q2 class **"advantage not shown"** (IT neither resolvably ahead of nor resolvably worse than cyclic loess): reported as such, never robust, counted toward the degradation point and not the break point. `q2Verdict` and three X6 cases (47 in all).
4. **B0-04.** Tie display order **CL, Qn, Sc, IT, Nn** (M0: CL, Qn, Sc, Nn): the selector lists Cyclic Loess, Quantile, Scale, None (`R/utils_omic_gui_config.R:1306-1307`); ITSD is a separate checkbox, default on (`R/mod_omic_norm_panels.R:49`), so the app's default "None" is IT and Nn needs the box unticked; without standards None is Nn. It governs only the display inside a tie group.
5. **B0-05.** KIT-292's records are in the tree; a **reader check** (`score-k293.R reader`) is the second script of the first counted request, after the parse check: it must reproduce RESULT-KIT-292 R.3 to four decimals (FDP excess, S1 at N0, mean power of the arm and of OR for L64 Qn, Sc, IT and M168 Qn, Sc, MC; 100 data sets and 25); a mismatch exits 1 before the simulation (a mechanics fault under VAL-54). `score-k293.R x1` (L64 A0 of the request against KIT-292's A0, 0 differing columns) runs after the base job of the first counted request.

## Design (ticket 5.1 to 5.3, 6.1 to 6.7)

- Cells (seed index c): Ln6 12, Ln12 13, Ln64 14, Lsh5 15, Lsh40 16, Lsh40up 17, Lf100 18, Lf400 19, Mn6 20 (`blocks` 3, standards by D3), Mn20 21 (`blocks` 4); M168s keeps c 4 (M168 with five standards by D3); L64 c 2. `blocks` divides `per` in every new cell (checked in B0).
- Seeds `188000000 + 100000 c + 10000 s + r`; D3 stream offset 1e9; D7 stream offset 1.5e9 (standard normals once per data set, scaled by sigma 0.1 and 0.25, the two levels paired); D7's T from the undistorted A0 (`A0u`) of the same data set; L-vd20 on KIT-188's VD 20 % mask (existing step).
- Arm to app control: CL = Cyclic Loess; Qn = Quantile; Sc = Scale; **IT = None with ITSD ticked; Nn = None with ITSD unticked**.
- Counted jobs (K188_JOBS; data sets): 1 Ln6, Ln12 e0 1-40, Ln6 n0 1-25; 2 Ln64 e0 1-40, L64 e0 (A0, Nn) 1-40, L64 n0 (A0, Nn) 1-25; 3 Lsh5, Lsh40, Lsh40up e0 1-30; 4 Lf100, Lf400 e0 1-30;
  5 L64 q2 1-40 (A0, nine variants, S0 on 1-5, I and nine A0v on 1); 6 Mn6 e0 1-40 (M0 and M1 merged), Mn20 e0 1-40, Mn6 n0 1-25; 7 M168s e0 1-40 (A0, Nn, A0s, IT), M168s n0 1-25 (A0, Nn, IT);
  8 L64 d7 1-40, L64 vd 1-40. Arms per unit as `lifecycle/predictions.md`. Reused arms (IT, Qn, Sc at L64; Qn, Sc at M168; A0 for CL at both bases) are KIT-292's rows on data sets 1-100 (N0 1-25); the oracle at the bases is KIT-188's rows; A0 and Nn at the bases run on 1-40 (pairs involving Nn on the 40 common data sets).
- Plans and timeouts on the KIT-188 basis (r1.2 table; timeout = 1.5 x the script's plan, at most 260): request 1 plan 160 min (scripts 175 and 55), 2: 165 (180, 35, 25), 3: 168 (240), 4: 127.5 (180), 5: 150 (215), 6: 131 (155, 35), 7: 108 (105, 50), 8: 154 (180, 40); priced ceilings 10.65, 11.00, 11.19, 8.50, 10.00, 8.76, 7.18, 10.29 core-hours (77.57 in all) plus scoring 1.33.

## Rules (the hashed scorer's header and functions are the rules)

- Estimands 6.1 (FDP pooled over families, q < 0.05, power, S1 at N0), paired excess over OR. Admissibility (6.4 step 1): S1 class at the N0 conditions (KIT-188's rule, edge 0.075, Bonferroni lower limit, family 19) and mean power more than 0.05 below the oracle's. Score (step 2): equally weighted mean over the scored E0 conditions (L: base, n6, n12, n64, sh5, sh40, f100, f400; M0: base, n6, n20; M1: base, n6), corner Lsh40up excluded and reported; Nn at the base on its 40 data sets.
- Step 3: **Bonferroni** over the 26 pairs (L 10, M0 6, M1 10), one z = 3.102 (Holm's step-down not used), "holds" only if the pooled lower limit is above 0 and no scored condition shows a resolved reversal at the same z (else "order depends on the design"; otherwise "tied"); each pair's sign pattern across conditions reported (RC1-03, descriptive). Ties stay ties, displayed in the order of item 4 above.
- 6.5 scaling classes (family 9, z 2.773); 6.6 Q2 (family 18: excess class t-based as KIT-292, against cyclic loess z 2.991; verdicts robust, degraded, breaks, advantage not shown; break-even drift = the smallest Q-dall level that breaks, with the next lower level as bracket; degradation point = the mildest not robust); 6.7 D7 (family 8, z 2.734) and L-vd20 (family 3, z 2.394).
- Tolerances: ID-I, ID-X and X8 largest |dlogFC| at most 1e-6 with identical calls; X1 0 differing columns (columns as KIT-292's X1); X4 in the set form; X3 a stop for A0, A0u, I, X, OR and Nn, reported for the other arms.
- Predicted outcomes (written before any result): L a clear order; M0 and M1 likely tied, whole or in part (K293-09).

## B0 record

B0 (run 46567394563, 2.63 core-hours) met every enumerated output; the one departure is the ID-I count (item 1). It was blind: no estimand was read. Speed was 0.55 of the model (one job, one runner type, AMD EPYC 9V45): recorded, not re-priced (plans stay on the KIT-188 basis).

## Budget and protocol

- VAL-464: accepted ceiling 85 core-hours, about 106 with the reserve, on the KIT-188 basis. Running ceiling = spent + the request's priced ceiling + the priced ceilings still to send + scoring, written in `runs.tsv` before every request; a request that would take it above 85 is not sent. Spent so far 2.63; at this declaration 2.63 + 77.57 + 1.33 = 81.53.
- At most two requests in flight. The first counted request is request 2 (the base job): parse check, reader check, L64 base job, X1, then Ln64 and the N0 base. A failure of the reader check or of X1 stops the other requests and goes to the coordinator (X1 a finding for the owner).
- VAL-54: each counted job once; a run whose own log shows a mechanics failure with no result produced or judged may be fixed and re-sent (at most three per item, in its own commit, predictions amended first); a run that produced a result is never re-run; an unpredicted verdict is a stop. The scorer is run once; a defect found after scoring is fixed once with a dated diff and every row re-scored once.
