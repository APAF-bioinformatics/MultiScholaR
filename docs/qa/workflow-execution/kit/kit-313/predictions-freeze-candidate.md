# KIT-313 section 5: freeze candidate (text only; nothing sent; not yet frozen)

Candidate additions to `predictions.md`, to be adopted (or not) by the coordinator in one freeze commit BEFORE the pilot. They do not
change any rule of KIT-313 r1.7 (sha256 `f46d366148e51950b7f217c9519d14349b315aa688666f38fab57d7382435b89`, checked 2026-12-05).

## F1 Run head A
Head A = `origin/v0.9-staging` 7815b1edc2ef439f619bdd9722f640d983fb2f8e. Its `R/` and `tests/` trees equal branch kit-313 14d1d12c3
(Addendum 2 READY): `git diff --stat 14d1d12c3 7815b1edc -- R tests DESCRIPTION NAMESPACE src inst` is empty (read 2026-12-05).
KIT-312 and KIT-315 are merged; the limits table is empty; share default 0.75. If KIT-314 merges into staging before a request, head A
is the commit named here, not the new staging tip (every request names its `package_commit`).

## F2 Pinned files as they stand (supersedes the hash tables above where they differ; A1 and A2 are in the amendment rows)
Base scripts (35e5a25a on `sim-k124-exact`; re-read 2026-12-05, all four equal the pins above). Run copies in `kit-313/sim/`:
`k313_common.R` 80f76cad...c38 (`80f76cadd541fd2954240ad1f7a5d93657bff5e3970fb31018899e59fdc78c38`), `s1_classic.R`
`88091b4a2eca1c0d94a13a4a2a942db60d3ac7b1b04bf10a88ae53d93e9fa237`, `s2_limpa.R`
`5c9da751afd0a8ad2af3ce97a1593927a8f6bd7205e7ecfca477167ec4400169`, `s3_trx.R`
`718a46449fd2a1ea08b17355f86ac63aa60ec4bd3d58f6db0a98b90a0d09da45`, `s4_lipid_metab.R` (after A1 and A2)
`5463f8d6e3b525f0fefa726bf3e6254d1a6980c6155281f395cdf847319470ff`, `k313_lifecycle.R`
`5e4aa29670255080c26a61f8fd5774915f41097b804fd94d67e824f1c33bbd69`. (The table in S5.1 lists the pre-A1 S4 and lifecycle hashes.)
If the S3 run copy is changed (see the open point in the readiness report), its hash is re-pinned here before the pilot.

## F3 Public groups (P10), read from committed kit-295 records only (`plan-config.tsv`, `declaration-inputs.md` item 34; `data/benchmark/` not opened)
| Design | Groups | Smallest group | Source / status |
|---|---|---|---|
| T-L4 design B (Z168) | 4 (4 materials, 15 batches, 60 units) | 15 | declaration-inputs.md item 34. VAL-556's premise ("p15 and T-L4 have more than 4") differs for T-L4: exactly 4; owner to be told, no decision changes |
| Quartet RNA (balanced, batch) | 4 (D5, D6, F7, M8; 3 per group) | 3 | plan-config rows; per-group size to be confirmed from the committed design table before the public request |
| SEQC A-B (per site) | 2 | 8 if 16 samples per site (samples_per_unit 16) | counted-plan.tsv |
| Schurch full, schurch_n6 | 2 (Snf2, WT) | 6 for `schurch_n6`; full: not read | plan-config rows |
| ST002402 lipid | 2 (B, A) | 6 if 12 samples per unit | counted-plan.tsv |
| p15 DIA / limpa, TMT | NOT determined from the records read | - | to read from the committed design/sample tables before the public request |
Status (inside/outside the calibrated domain) cannot be written until the limits commit; it is a post-run column.

## F4 Public run estimate (ceiling 75 core-h; counted per-request script minutes, `kit-295/counted-plan.tsv`; project minutes x 4 / 60)
Cells per set: four shares plus `first_pass_nulls_legacy` (references reused under 5.1). Audit 2.4's 56 core-h for four shares; five cells
~ 70 core-h before the one-unit lifecycle (at most 2 probes, ~3 core-h) and TMT: leaves ~ 2 core-h reserve against 75. The pre-send estimate
must be written per request after the harness option ids exist (none exist today: `first_pass_nulls_s075`... are in no branch).
Omission order if over: 0.50 cells of all sets, then 0.10 cells of lipid/metab; never `s075`, legacy or TMT.

## F5 Pilot requests
Four drafts in `request-drafts/` (one per simulator; seeds 9001-9020, all cells, arms 1,2,7,23,31-34,41-43; not on run-tests). Projection to
commit per simulator before the setting request (5.6): per-cell seconds per seed from `*-timing.tsv`, k distribution per cell, S and A of the
single-cell strata.
