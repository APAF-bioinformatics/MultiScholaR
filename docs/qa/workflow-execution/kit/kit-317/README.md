# KIT-317: fetch-once cache of the public gold-standard inputs

Purpose: the 14-request counted re-run on 0.9.2 downloads each public input once, not once per request. The 0.9.1 counted run
stopped cells at `range request failed` from PRIDE (results audit R-11, ledger VAL-557). Inputs, URLs, sizes and SHA-256 are
those of the 0.9.1 ticket manifests (freeze `759d4abd5`, run commit `1e223c96b`); nothing is changed in them.

## What is here

| file | role |
|---|---|
| `input-manifest.tsv` | the 0.9.1 manifests of tickets 160, 161, 162, 163, 165, 166, 168 in one table: 46 rows, 44 distinct SHA-256, 1,877,289,251 bytes: the 45 rows of the 0.9.1 tickets plus one declared extra row, the ERCC ExFold table `cms_095046.txt` (4,086 bytes, ticket column `counted.R`; source: `counted.R` at `1e223c96b`, two call sites, `declaration-inputs.md` item 11; no ticket `inputs.tsv` holds it). The fill script allows exactly that row. The cache key is `k317-inputs-v1-` plus the first 32 hex digits of the SHA-256 of this file. |
| `k317-cache-lib.R` | helpers: `k317CacheStatus`, `k317VerifyAll`, `k317Download()` (the `download =` function for `msrval::valFetchInputs`), `k317RestoreMembers()` |
| `k317-fill.R` | the cache-fill script (one request, once) |
| `k317-restore-check.R` | restore-and-verify check (a tiny request; also the model for the hook in a counted script) |
| `run-tests-input-cache.diff` | the change to `run-tests.yml` and the run-tests README on branch `run-tests` (already applied there) |
| `lifecycle-plan.md` | the two lifecycle requests and their pass rule |

## Mechanism

1. Fill request: `k317-fill.R` reads `k295-lib.R` and the manifests from `1e223c96b` with `git show` (request `fetch_refs`
   `["k295-run-fetchfix"]`), refuses unless `input-manifest.tsv` equals those manifests, downloads each distinct file once by the
   0.9.1 transport (https, then http, then ftp for `ftp.pride.ebi.ac.uk`; resume; 8 attempts), reads the four IonStar members
   from the 4 GB zip by range (the zip itself is never stored), checks size and SHA-256, re-hashes the finished folder, and only
   then writes `COMPLETE`.
2. `run-tests.yml` (scripts job): when `package_commit` carries `input-manifest.tsv`, `actions/cache/restore` restores
   `$RUNNER_TEMP/k317-input-cache` under key `k317-inputs-v1-<first 32 hex of the manifest sha256>`. After the scripts, a step
   saves it with `actions/cache/save` only when `COMPLETE` exists and the restore was not a hit. The step also writes
   `input-cache.txt` (key, hit, bytes) into the `scripts` artifact. Requests without the manifest in their tree are unaffected.
3. Counted request: the script calls `k317CacheStatus()` and passes `download = k317Download()` where it passed `k295Download`
   (and `k317RestoreMembers(161, "ionstar_zip", exdir)` in place of `k295FetchZipMembers`). Every copy out of the cache is checked
   by size and SHA-256; a damaged copy is deleted (the blob stays in the cache) and the call stops with class `k317_cache_mismatch`; a missing blob or unknown URL
   stops with `k317_cache_miss`. There is no silent re-download: only a request that declares `"env": {"K317_ALLOW_DOWNLOAD": "1"}`
   lets a MISS (never a mismatch) fall through to the 0.9.1 transport, and `valFetchInputs` still enforces the manifest hash.

## Limits

- Cache size about 1.88 GB. A GitHub cache entry is restricted by the repository limit of 10 GB in total (this repository: 0 bytes
  used before the fill) and is evicted after 7 days without access or when the repository exceeds the limit. Every restore counts
  as access. If it is evicted, a counted request refuses (`k317_cache_absent`); re-run the fill request under a new name.
- Caches are scoped to the branch ref: the fill and the counted requests must all run on `run-tests` (they do: `workflow_dispatch --ref run-tests`).
- A cache key cannot be overwritten. A change of `input-manifest.tsv` changes the key; to refill the same manifest after a bad
  fill, change nothing and delete the entry (`gh cache delete <key>`) first.
- Why not a results artifact: `scan.R` withholds `.zip`/`.tar.gz` files from every upload, and a script cannot authenticate a
  cross-run artifact download without handing it a token. Why not the download in every request: that is what failed in 0.9.1.
- Any request whose package tree carries `input-manifest.tsv` restores the cache (1.44 GiB) and so resets the 7-day eviction clock; this is accepted (audit F-05).
- The repository is public: a workflow run on `run-tests` (or a pull request with that base) can restore the entry. Every file is public at its own URL; the ExFold file has no stated licence and is used inside jobs only (declaration item 12).
- Before saving, the workflow checks the marker's manifest hash against the key's manifest, that the folder holds only `blobs/`, `input-manifest.tsv` and `COMPLETE`, and `sha256sum -c` over the blobs; any mismatch means no save (`save_refused=` in `input-cache.txt`). Bytes in `input-cache.txt` are measured over blob files; lines copied from the marker carry the prefix `marker_`.
- Divergence recorded: the run-tests README rule "no cache of any kind" now has this one exception (public files only, no token).
- Generator sizing (N-10): `harness/k317-make-requests.py` scales the 0.9.1 measured seconds by the share of the 0.9.1 cells each script runs. No 7.1 cell factor exists yet because no BD cell exists. When S3 lands (`S3_LANDED`), recompute and re-record `sizing.tsv` and every affected timeout, with `none` (BD) in both R6b jobs.
- L0 (N-04): `--l0` reads the pinned cell list `harness/l0-cells.tsv` and the three pinned per-job maps `harness/l0-map-<job>.tsv` (hashes in `harness/l0-maps.sha256`, built by `k317-make-l0-map.py` from the baseline store). The generator refuses a map that is absent, untracked, or differs from its pin, judged on `git show <package-commit>:<path>` when a real `--package-commit` is given (Q-05) and on the working tree for the placeholder; blind-compare re-checks the pin in the job (`K317_MAP_SHA256`, class `k317_map_sha`). The projection is checked against the **26 core-h** L0 ceiling (DISPATCH-STATE 2026-12-05, L0 ceiling 26).
- L0 stop rule (P-05, coordinator decision 2026-12-05): each L0 request is cancelled by the coordinator if its run exceeds 1.5 times its projected minutes (`l0-projection.tsv`, rows `STOP-RULE job x`); the coordinator also cancels any L0 request still running once the cumulative L0 core-h across requests reaches 26 (Q-03: the 1.5x rule applies per request on top).
- L0 export (P-01): no count of any kind leaves. Exported tables pass `k317L0Sanitise` (numeric columns outside `K317_L0_NUMERIC_OK`, `n_rows` and `n_bad` are dropped; `NA`, `NaN` and `Inf` count as missing when a column is judged numeric; digits in a `status` column are masked as `#`; Q-01) and the guard refuses any exported tsv that still holds one. `induced` cells are left out of the identity compare and have their own status column (P-03).
- S3 (branch `kit-317-s3`, PROVISIONAL until KIT-314 lands; final re-pin on the landed commit): (1) the report step reads the job's uploaded `plan-columns.tsv` (`score-job.R` adds `option` and `replica`, T-01), `replica-runs.txt` is written in every job (empty when none, T-02) and must equal the plan's replica runs (T-03), the results folder must be empty and is built in a temporary folder and renamed (T-04), the note names only files that lost rows (T-05), and `pair-concordance.tsv` loses its job-b `none` rows like the other set files; design BD `none` runs are marked as replicas by option, not by the design-A run name (`counted.R`). (2) The record fields: lipid and metabolomics read the five design-correlation names as `<field>_per_assay`, their estimator reads `not_written`, and `record_fields_all_present` is read over the fields the cell's option writes (`not_applicable` for any other). (3) The maps drop `call_counts` only for the 5 transcriptomics `first_pass_nulls` pairs (U-04, amended T-04; the other 10 `first_pass_nulls` pairs keep it) and gain within-job BD pairs; the generator records the sha256 of `l0-cells.tsv`. (4) `counted.R` parses `bd` and `bdn2` (design BD, variant N1 and N2); the design BD step enters the declared batch level by level through the design tab (`k295BatchDesignScript`, KIT-314 inputs `batch_value` and `assign_batch`); `l0-cells.tsv` carries the TMT, SEQC, qpair and lipid_s3 batch cells. The 17 counted jobs get no BD cells yet: their sizing (N-10) waits for KIT-314 to land. **The S3 projection is 26.7 core-h, above the 26 core-h ceiling used before VAL-610:** the generator refuses without `--accept-over-ceiling`; the ceiling and both stop texts are set from the VAL-610 value (final projection x 1.1) at the re-pin, not a fixed 26. The stop rule is whichever binds first, the VAL-610 total cap or the per-job 1.5x rule. Base `est_min` values and the cell counts before and after S3 are in `l0-cells.tsv` (`base_est_min`, `cells_before`, `cells_after`; scaling factor = after/before; the generator refuses a row that does not follow it).
- S3 repair pass (Addendum 6): U-02 `k295BatchDesignScript` per omic (prefix read from the design step's `press`, `design_matrix-builder-` for proteomics with `tech_rep = FALSE`, names entered through the same `e2e_match_available_values` mapping as the design step); U-04 above; U-05 the report filter refuses a job-b replica list unless `k317-replica-check.R`'s `replica-check.tsv` shows every listed run `equal` in both fields (no `missing`); U-06 supplied controls: `protected_kept_sha256` is required whenever a list was held and a null key reads `none_kept` (landed writer, `R/func_general_ruv_factor_count.R:827-832` at v0.9-staging 0ff3ca69d), `ruv_control_count_kept_by_exemption` is required only when a control was kept (the coordinator's wording; the audit text words it the other way round); U-11 record slips.
- Open landing items (listed, not repaired; each with the audit's repair): U-01 re-pin on the landed KIT-314 commit; U-03 every batch arm checks the applied `ruv_design` against the requested option, a mismatch makes the cell `invalid_option_reset` (never scored, reported); the expected qpair and lipid_s3 refusal is observed as the GUI closure or reset, not as a completed cell; U-08 settle against declaration 1.3 at landing; U-09 the VAL-610 over-run rule above; U-10 audit repair listed in the generator's `open_items`; counted-job BD cells and N-10 sizing wait for KIT-314. U-05 is done now (see above).
- L0 reading rules: an absent import state shows only as a missing supplied status row and a `missing` supplied pair; the import level and `import_ids_present_for_supplied_arm` stay private. A lost cell's status row uses the run name as `cell_key`, not the `set|unit|route|option|variant|design` key.
