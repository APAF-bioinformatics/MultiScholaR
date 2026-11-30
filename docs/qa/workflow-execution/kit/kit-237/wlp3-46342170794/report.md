# WL' run 46342170794 (request wlp3-20261130; ref run-k237-journey b0b1b639; commit under test 58347905) read against the predictions

Read, not interpreted, except the section marked "Mine". Predictions: outcome-r18.md 9 and outcome.md 3.1 (outcome-r18.md here).

Fetch: `fetch-journey-log.sh 46342170794` (kit-237 66bf6b54): 105 tables, 93 with a printed hash, all 93 match in one
form with the printed byte count (88 `match_crlf`, 5 `match_lf`: known.tsv and the four DA result tables, which R and git wrote
with LF); 12 `not_compared`: the `msr-lines-app-*.log` blocks, which print the `MSR-` lines filtered out of each application
log (a filter of a log file, not a file on the runner, so the step prints no hash for them). No table line held a colour
escape. The coordinator's "94" is 93 hashed tables here (the 94th figure counted the header row).

1. Planted check, then the real one (`environment-workflow.tsv`): planted_commit d4e4270f413b74a8b3b53ed386b5ee042c0365e5;
   planted_commit_check pass; commit_under_test 583479054bb13fecff67babb9dc57409b995ae38; package_commit the same;
   commit_check pass. WL-0 rows: "a deliberately wrong commit under test stops at the same check ... pass"; "the bundle's commit
   accepted ... pass 583479054bb13fecff67babb9dc57409b995ae38 583479054bb13fecff67babb9dc57409b995ae38". (The job log's
   `val_product_tree_mismatch` / `val_product_tree_ok` lines are in the log, not in the tables.)
2. Outbound: outbound_probe `github.com 140.82.114.4 443`; outbound_r_said `failed: 140.82.114.4:443 cannot be opened`;
   outbound_control_connected `True`; outbound_drop_r `yes`; outbound_log_polled_seconds 25. WL-0 row "outbound block: the installed
   application's R cannot reach an address the runner reaches at the same time ... pass"; "the block attributed: a firewall DROP
   logged for R's attempt ... recorded". By hand: the shell connected, R's message is a connection failure, a DROP for R's
   attempt is logged: case 1. This standalone WL' uses `k237Verdict`, which prints no case line (only `k237VerdictWJ` does), so
   there is no printed case to compare; the criterion row is the printed result.
3. verdict.txt: "instrument proven on Windows (WL-0, WL-0u, WL-1 to WL-4: 23 pass, 0 fail, 1 recorded)" and "WL-5 passed".
4. Per route. Rows (lifecycle.tsv), all `pass`: label-free WP1: WL-4 (a), (b) (shown 19, planted copy 18), (c); WL-5 "9 agree, 4
   DOM only"; WL-2 (S1 refused after 61.8 s with the base directory message, terminal screenshot named); WL-3 (S2 crashed, port
   refused after 2 s); WL-D; WL-M (PM timeout after 120.3 s, progress dialog "KIT-237 planted progress dialog (75 s)"); WL-0u
   on all four routes (2 of 2, 2 of 2, 1 of 1, 2 of 2). WL-5 lipid "8 agree, 5 DOM only", metab "8 agree, 5 DOM only", trx "7
   agree, 0 DOM only". Lipid and metab S6.1: `complete` (84 s and 81.5 s) on the first press; steps.tsv holds no `S6.1w` row.
   Observation on both: "H-1 idle reached; last look: enabled after 0.0 s; seen disabled for 0 (never) s". S5.4 on both:
   `refused` after 60.8 s with "No internal standards found" (lipid: Pattern ^IS_|ISTD|Internal|_IS, columns LipidName,
   LipidClass; metab: Pattern ^ITSD|_d[0-9]+$, column Feature.Name); S5.5 onward completed. Every other step of WP5-lipid,
   WP5-metab and WP5-trx (to S8) is `complete`.
5. Findings (findings.tsv, 9): F01 WP1 S6.2 kind 3 planted (WL-4 c); F02 WP1 S8 kind 3 planted (WL-4 a); F03 WP1 S8.3 kind 4 planted
   (WL-4 b); F04 WP2 S1 kind 1 (the planted missing base directory, WL-2); F05 WP3 S2 kind 1 (the planted crash, WL-3); F06 WPd S2
   kind 5 (the planted deadline, WL-D); F07 WPm PM kind 1 planted (WL-M); F08 WP5-lipid S5.4 kind 1 and F09 WP5-metab S5.4 kind 1
   (K12, declared known). No other finding; no kind 2, 3 (unplanted), 4 (unplanted) or 6.
6. Recorded, not judged (numbers.tsv): label-free N1 proteins 400 (shown 400, saved 400), samples 10; N2 KO_vs_WT 19 shown, 19
   saved. Earlier values: 394 proteins and 17 significant at 828dd105 (the 394 as quoted by the audit; the same N1 row now reads
   400). Metab N2 0 = 0 across the two assay files; lipid DA significant 4 (observation S8.3), as at 828dd105; K222 sample keys 6 = 6.
7. sessions.tsv: first session start 03:10:50Z (WP1), last stop 03:35:49Z: 24.98 minutes. (At 828dd105 the same span was 31.2.)
8. Job: Windows job 02:39:05 to 03:35:57Z = 56.9 job-minutes = 3.79 core-hours (4 cores); Plan job 5 s; the whole run 57.1
   minutes. Against 68 job-minutes / 4.53 expected and 90 / 6.00 ceiling.
9. Public log: the tables hold no `fastduckdb`, `fastlimpadpc`, token shape or `DEPS_READ_TOKEN`. In the whole log, the names of
   the two internal packages occur in the existing library steps (versions and the commit of fast_duckdb) and in the check step's
   own echoed text (the forbidden-name pattern at line 82054); `workflow-diff.txt` (33,684 bytes) was withheld by the check
   ("forbidden string or token shape"), as in WL and WL'. The tables show the runner user name `runneradmin` (73 times), the probe
   address 140.82.114.4 (GitHub's) and 127.0.0.1. `::stop-commands::` was in effect while the tables printed. The check step's
   echoed script and the log's step echoes carry the colour codes that made `gh api` refuse the log (fixed in the fetch script).

## Mine (marked as the implementer's reading, not an observation)

- Instrument proven on today's tree (58347905), for the route and driver files at 44efa643: yes, by the verdict as printed
  (0 fail, all declared classes present, WL-0u on four routes, WL-5 passed on every route, S8 reached on each).
- H-1/H-2 on Windows: not shown to be needed or to work as a wait. On both routes the button was enabled at the first look after H-1
  reached idle ("seen disabled for 0 (never) s"), and S6.1 completed on the first press with no second press. What the run shows
  is that, with the wait in place, the first press is not refused. It does not show that KIT-261's disable was ever visible (the
  observation never saw the button disabled), so it cannot separate "the disable arrived and H-2 waited" from "no step was
  running". K14's escape clause ("H-1 not reached") did not occur.
- J02: span 24.98 minutes; max(45, ceil(1.4 x 24.98) = 35) = 45, so `wlprime_deadline_minutes` stays 45.
- Before WJ': J05 as KIT-284 (screenshots, per-step JSON, R logs), then the stage merged to staging (this run proved the stage on
  staging's guard, with the guard fix), the WJ' request at the release commit (`deadline_minutes` 105, `wlprime_deadline_minutes`
  45, `timeout_minutes` 160), and the rehearsal if wanted. Not shown by this run: user mode beyond S2 on lipid, metab and trx,
  label-free S9 and S10 in user mode, the WJ rows and `k237VerdictWJ` (they run only in WJ').
- Unrelated: the label-free N1 reads 400 proteins where the audit quoted 394; the difference is a recorded number, not a finding.
