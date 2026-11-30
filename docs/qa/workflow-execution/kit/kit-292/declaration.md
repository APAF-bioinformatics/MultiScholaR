# KIT-292 declaration (committed alone, before any counted run; ticket 11.4)

Written 2026-12-01 after B0 (run 46515595266) and Implementation review 1 (IR1-01 to IR1-04), on the coordinator's rulings.

## Binding

- Scripts commit: `6cec08312964ecfb9e58055287119d860eb5a2af` (branch `kit-292`, on staging 92334cab with KIT-188's harness commit
  `f1cc201a09dd213fb700cb3c81b6ef8c3c0a5f64` merged as `892a90888`, the same KIT-188 head KIT-291 merged). The package commit of every counted request is
  the commit that adds this file (named in `runs.tsv`); `tools_ref` is empty (the package commit's tree holds the library tooling).
- SHA-256: `sim-k292.R` 2b24d4c13413777a68d878e8426dc56db69d395a7960bbac70c40f8a7a092d61; `score-k292.R`
  b9b9b7d2efaffbe1d7893d45afc8a6cad760b78084f60ae43a5e59eb82dc0ff8; `parse-check.R` 787aaa48dedcfd8ead9736e7e0edd5203633684d7bf1b0040dc05aa202dee83c;
  KIT-188's `sim-k188.R` b569d1c69b6b20e4d168ee7884d35e490e613396b8a2e4b847bd2dcbb1aa7a17 and `score-k188.R`
  ae666088981fb8c944c7c41cb32183f4546e4858b5f3f207e4a20ecec0acbe64.
- Diff of `sim-k292.R` from `sim-k188.R`: the header of the file lists it (items 1 to 6); `generate()` (`sim-k188.R:192-337`) is byte-identical (X7, held by the
  parse check of run 46513040547 on 07d0398d, and checked again in B1's request).
- **Change after B0 (diff 07d0398d..6cec0831 of `sim-k292.R`, 47 lines of diff; `score-k292.R` +30 lines):** (1) X4 in the set form (`k292TestedSets` and the X4
  line of `runConditionK292`); (2) the scorer: X3 for B3's arms is reported, not a stop; X4 compares each arm's per-family `lost` with A0's and, in B2, OR's
  per-family `lost` (KIT-188 rows) with A0's. No journey, arm, identity, tolerance or estimand changes.

## Arms, data sets, tolerances, rules (as ticket r1.3 sections 5 to 6; not repeated here)

- Arms A0, A0f, A0c, I, X, OR; B3: Qn, Sc, IT (L64), MC (M168); Qn and Sc keep ITSD on at L64; the correlation step is on except in A0c and X; MC's median is over T's
  features of the assay (accepted, IR1 "B3 design choices"). Jobs: b13 (B1 with B3's arms on data sets 1 to 20, E0 none), b2 (B2, data sets 1 to 100, L64 E0 VD 20 %),
  b3e (data sets 21 to 100, E0 none) and b3n (data sets 1 to 25, N0 none). B3 = yes (VAL-453): family 13, level 0.025 / 13, edges +0.025 (FDP excess over OR) and 0.075 (S1).
- Identity tolerances: ID-F and ID-C byte-equal; ID-I (mask none) and ID-X largest |dlogFC| <= 1e-6 with identical calls; ID-I at VD 20 % reports that both arms reach the DA.
- Seeds and data sets 1 to 100 as KIT-188 (reuse accepted, K292-11).

## Rulings recorded here

1. **X4 (IR1-01).** Per (assay, contrast) family the set of T features with a finite p equals A0's, and the DA family equals T. The earlier wording "`lost` = 0" is false where
   the mask leaves a T feature untestable (KIT-188: `lost` > 0 in 328 of 800 L64 and 766 of 1,200 M168 families at VD 20 %, NO = OR per family). **B0's 33 FALSE X4 rows
   (all at E0 VD 20 %, `lost` 1 to 3 per data set in every arm) are a check-wording defect decided before this declaration (VAL-54: no result judged, nothing re-sent).**
   The set form is first exercised in B2 (B1 is at mask none, where `lost` is 0 by construction); a failure is an instrument stop of scoring.
2. **Blindness deviation of B0 (IR1-02).** At E0 VD 20 % B0's ID-I row wrote the largest |dlogFC| (0.0197, 0.0232, 0.0207) and "same calls" (FALSE for data set 401), beyond the
   enumerated "both arms reach the DA" of ticket 11.3 (`close_to` writes both whether or not the row is judged). B0's blindness therefore did **not** match its enumerated outputs
   at that row. No decision depends on it (B2's contrast, level and classes were fixed in r1.3 before B0; data sets 401 to 403 are never scored; neither figure is an FDP).
   Disclosed; B0 is not re-run. Wherever an earlier report says blindness held, this paragraph corrects it.
3. **X3 (IR1-03).** A stop for every arm except B3's (Qn, Sc, IT, MC), for which it is reported.
4. **Budget (IR1-04).** The KIT-188 basis stays for plans, timeouts and the remaining-at-ceiling figure (ticket 10, no re-pricing from B0). Running ceiling = actual spend plus
   remaining at ceiling, written into `runs.tsv` before every request; a request that would cross 42.8 stops and goes to the coordinator. Spent: parse 0.83 + B0 3.24 = 4.07;
   remaining at ceiling 37.84 (b13 8.05, B2 5.26, B3 24.53); running ceiling 41.91. The parse check is the first script of B1's request (no separate parse request).
5. **B3 = yes and the accepted figures (VAL-453):** 36.8 expected, 42.8 ceiling, 53.5 with reserve.

## Addendum (2026-12-01, before B2 and B3): dated scorer diff BR1-02, SHA-256 of the r1.3 file
- `score-k292.R`: a stop on any duplicate (cell, scenario, mask, rep, arm, assay, contrast, scoreset) row before scoring (the scorer pools by data set, not by job); no rule change.
  Its SHA-256 is recorded in `runs.tsv` with the request. The rules are frozen in the bound, hashed scorer (`classB2`, `classAgainst`, `armWord`, FAMILY 13,
  EDGE_FDP 0.025, EDGE_S1 0.075), not in the git-ignored ticket; ticket r1.3's SHA-256 is 16cc0cf2b965eb636c536c61175d013964790ed8488af1c03057aede6c732fee.
- Request ranges are exact: b2 1-100 (L64), b3e 21-100 (L64 and M168, one request each), b3n 1-25 (both cells, one job).
- Budget: running ceiling = spent 9.41 + remaining at ceiling (b2 5.26, b3e L64 8.01, b3e M168 10.00, b3n 5.88, final scoring 1.33) = 39.89 against 42.8.
