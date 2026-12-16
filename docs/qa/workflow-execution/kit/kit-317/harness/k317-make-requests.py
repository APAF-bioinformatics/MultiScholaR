# KIT-317 (audit section 4): the 0.9.2 counted-request generator. Replaces kit-295/make-counted-requests.py for 0.9.2: 17 jobs, token grammar
# of counted.R only, sizing asserted and recorded, both plan checks run by full path before anything is written, no 0.9.1 network scripts,
# no K317_ALLOW_DOWNLOAD, L0 requests per 8.1 (i), the workflow blob and the pinned instrument hashes recorded per request.
# KIT-295 third run (0.9.3): the sizing seconds are the 0.9.2 counted jobs' measured script seconds (the design BD cells are in them), the Wilcoxon
# supplementary cells (token wx, D5, VAL-967) are added to qbal and schurch-full, r4a is two requests (its two scripts and their scoring do not fit one
# job at the 345-minute cap), and `--prefix` names the run (default k317, the 0.9.2 names the harness tests read).
# Usage (package root): python3 <this file> --out <scratch dir> [--package-commit <sha>] [--l0] [--workflow-blob d7d75265] [--prefix k317]
# It writes into --out only (never into run-tests); sending is the coordinator's freeze step.
# Hidden option --inject <kind> (fixtures): network_script, allow_download, unknown_token, oversize, l0_score, missing_baseline, bd_token.
import argparse, collections, csv, json, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
KIT = "docs/qa/workflow-execution/kit"
H = KIT + "/kit-317/harness"
PLAN_CHECK_HARNESS = H + "/k317-plan-check.R"                 # baselines (modes requests and plan)
PLAN_CHECK_SCORER = KIT + "/kit-317/scorer/k317-plan-check.R"  # producer columns (plan.tsv [--files])
COUNTED = KIT + "/kit-295/counted.R"
SCORE_JOB = KIT + "/kit-295/score-job.R"
BLIND = H + "/k317-blind-compare.R"
PINNED = [COUNTED, SCORE_JOB, KIT + "/kit-295/k295-lib.R", KIT + "/kit-295/k295-cell.R", KIT + "/kit-295/plan-writer.R", KIT + "/kit-295/plan-config.tsv",
          H + "/k317-harness-lib.R", PLAN_CHECK_HARNESS, PLAN_CHECK_SCORER, BLIND, H + "/k317-replica-check.R", H + "/k317-report-filter.R", H + "/k317-refused-cells.R", H + "/k317-collate-checks.R", H + "/k317-check-artifacts.R",
          KIT + "/kit-317/k317-cache-lib.R", KIT + "/kit-317/input-manifest.tsv"]
NETWORK_SCRIPTS = re.compile(r"(^|/)(lifecycle|fs-gate|fetch-check|prep-run|fr|dl-check|names-[A-Za-z0-9_.-]*|truth-16[03]-check|probe[A-Za-z0-9_.-]*)\.R$")
ALLOWED_SCRIPTS = {COUNTED, SCORE_JOB, BLIND}
GROUP_TOKENS = ("counted", "units", "opts", "n2", "designb", "replica", "bd", "bdn2", "wx")   # = K317_ONLY_TOKENS of the harness lib (the fixture ties them)
SETUP_MIN, SCORE_FIXED = 15, 15      # runner set-up allowance (cache restore included) in the 345 rule
TIMEOUT_CAP, JOB_CAP, MARGIN = 280, 345, 1.5
FULL = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,supplied_controls,none"
NOSUP = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,none"
LIMPA = "legacy_covariates,legacy_correction,groups_all_features,first_pass_nulls,supplied_controls,none"
H_EXTRA = "sets=A15,C,H;c_levels=0,2;c_n=10"
# One row per counted script: job, ticket, family, kit number, route, extra, units token, opts, n2, designb, replica, measured script seconds of the
# 0.9.2 counted job (KIT-317, `k317-counted-092/*/scripts/scripts.tsv`; the design BD cells are in them), fraction of the cells the script runs (1.0), prep minutes
# (fixed part), measured score seconds (the whole request's, on one of its rows)
JOBS = [
 ("r1a-dia", "KIT-296", "proteomics", "160", "prot_dia", "datasets=p15", "p15-full", FULL, "", "", "", 2028, 1.0, 12, 35),
 ("r1b-limpa", "KIT-296", "proteomics", "160", "prot_dia_limpa", "datasets=p15", "p15-full", LIMPA, "", "", "", 2515, 1.0, 12, 62),
 ("r2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq", "datasets=cox", "cox-full", FULL, "", "", "", 1051, 1.0, 6, 12),      # the Cox amendment's script (VAL-702; k317-r2cox-amend), which holds the supplied cell
 ("r2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq_fragpipe", "datasets=ion1", "ion1-full", FULL, "", "", "", 1067, 1.0, 6, 0),
 ("r2-lfq-tmt", "KIT-296", "proteomics", "162", "prot_tmt", "datasets=tmt", "R0-full", FULL, "", "", "", 1531, 1.0, 8, 138),
 ("r3-tmt-tech", "KIT-296", "proteomics", "162", "prot_tmt", "datasets=tmt_tech", "tmt_tech-full", "technical_replicates,none", "", "", "", 2241, 1.0, 8, 129),
 ("r4a-trx-quartet-bal", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^qbal", NOSUP, "", "", "", 2840, 1.0, 1, 2170),      # the 0.9.2 resend of qbal alone (script and score seconds)
 ("r4a-trx-quartet-pairs", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^qpair-", NOSUP, "", "", "", 5735, 1.0, 8, 646),
 ("r4b-trx-quartet-batch", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^qbatch-", NOSUP, "", "", "", 3601, 1.0, 8, 756),
 ("r5a-trx-airway-seqc", "KIT-297", "transcriptomics", "168", "trx_screen", "-", "airway-full", NOSUP, "", "", "", 307, 1.0, 2, 0),
 ("r5a-trx-airway-seqc", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=seqc", "re:^seqc", FULL, "", "", "", 4910, 1.0, 8, 1368),
 ("r5b-trx-schurch", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=schurch_full,schurch_n6", "schurch-full", NOSUP, "", "", "", 600, 1.0, 8, 416),      # split in two (the wx token is for schurch-full only); 0.9.2 measured the two together, 1389 s: schurch-full is 5 of 55 cells, its share is raised to 600 s for the fixed part
 ("r5b-trx-schurch", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=schurch_full,schurch_n6", "re:^schurch-n6", NOSUP, "", "", "", 1389, 1.0, 8, 0),
 ("r6a-metab-a15-c0", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^(A15|C0_)", FULL, "", "technical_replicates,none", "", 5111, 1.0, 4, 103),
 ("r6b-metab-h-a", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^H[0-9]+[ab]$", "legacy_automatic,legacy_manual,supplied_controls,none", "", "", "", 7553, 1.0, 4, 152),
 ("r6b-metab-h-b", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^H[0-9]+[ab]$", "groups_all_features,first_pass_nulls,none", "", "", "none", 5736, 1.0, 4, 161),
 ("r6c-metab-c2", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^C2_", FULL, "", "technical_replicates,none", "", 5088, 1.0, 4, 99),
 ("r7a-lipid-s0", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s0,lipid_s1", "re:^lipid_s0-", FULL, NOSUP, "", "", 8341, 1.0, 5, 109),
 ("r7b-lipid-s1", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s0,lipid_s1", "re:^lipid_s1-", FULL, NOSUP, "", "", 4684, 1.0, 5, 65),
 ("r8a-lipid-s2", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s2,lipid_s3", "re:^lipid_s2-", FULL, NOSUP, "", "", 7878, 1.0, 5, 104),
 ("r8b-lipid-s3", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s2,lipid_s3", "re:^lipid_s3-", FULL, NOSUP, "", "", 6927, 1.0, 5, 64),
 ("r9-lipid-full", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_full", "re:^lipid_full-", FULL, NOSUP, "", "", 5063, 1.0, 5, 181),
]

# U-04 of the counted jobs (declaration 1.3, 7.1; KIT-314 landed at 61a21c02): the design BD tokens of a script and the cell factor of its sizing.
# key = (request name, units token) -> (bd options, bdn2 options, base cells of the script, added effective cells: refusal-only cells at 0.8).
BATCH3 = "batch_in_model,groups_all_features_batch,none"; BATCH2 = "batch_in_model,groups_all_features_batch"
# The fourth value (added effective cells) is 0 throughout: the sizing seconds are the 0.9.2 jobs' measured seconds, which already carry the design BD cells.
BD_PLAN = {
    ("r2-lfq-tmt", "R0-full"): (BATCH3, "", 6, 0),
    ("r3-tmt-tech", "tmt_tech-full"): (BATCH3, "", 2, 0),
    ("r4a-trx-quartet-bal", "re:^qbal"): (BATCH3, "", 5, 0),
    ("r4a-trx-quartet-pairs", "re:^qpair-"): (BATCH2, "", 60, 0),      # refusal-only: no none (BD)
    ("r5a-trx-airway-seqc", "airway-full"): (BATCH3, "", 5, 0),
    ("r5a-trx-airway-seqc", "re:^seqc"): (BATCH3, "", 30, 0),
    ("r6a-metab-a15-c0", "re:^(A15|C0_)"): (BATCH3, "", 88, 0),
    ("r6b-metab-h-a", "re:^H[0-9]+[ab]$"): ("batch_in_model,none", "", 80, 0),
    ("r6b-metab-h-b", "re:^H[0-9]+[ab]$"): ("groups_all_features_batch,none", "", 60, 0),
    ("r6c-metab-c2", "re:^C2_"): (BATCH3, "", 80, 0),
    ("r7a-lipid-s0", "re:^lipid_s0-"): (BATCH3, BATCH3, 120, 0),
    ("r7b-lipid-s1", "re:^lipid_s1-"): (BATCH3, BATCH3, 120, 0),
    ("r8a-lipid-s2", "re:^lipid_s2-"): (BATCH3, BATCH3, 120, 0),
    ("r8b-lipid-s3", "re:^lipid_s3-"): (BATCH2, BATCH2, 120, 0),      # refusal-only
    ("r9-lipid-full", "re:^lipid_full-"): (BATCH3, BATCH3, 60, 0),
}
# KIT-295 restart D5 (VAL-967): the supplementary cells that run the Wilcoxon rank-sum test (token wx, variant WX): key = (request name, units token) -> (options,
# cells of the script in the 0.9.2 measurement, cells added). Only the two large-group sets (quartet_bal 63 against 63, schurch_full 42 against 44).
WX_PLAN = {
    ("r4a-trx-quartet-bal", "re:^qbal"): ("none", 8, 1),      # 5 options and 3 design BD cells in the 0.9.2 resend
    ("r5b-trx-schurch", "schurch-full"): ("none", 5, 1),
}
def wx_of(j):
    """(wx options, cell factor of the added Wilcoxon cells) of a counted script."""
    w = WX_PLAN.get((j[0], j[6]))
    return (w[0], (w[1] + w[2]) / w[1]) if w else ("", 1.0)

def bd_of(j):
    """(bd, bdn2, cell factor) of a counted script (the factor of the Wilcoxon cells is in it)."""
    b = BD_PLAN.get((j[0], j[6]))
    f = wx_of(j)[1]
    return (b[0], b[1], (b[2] + b[3]) / b[2] * f) if b else ("", "", f)

SKIP_R_CHECKS = False

class GeneratorRefusal(Exception):
    pass

def refuse(msg):
    raise GeneratorRefusal(msg)

def l0_out_pattern():
    """The allowlist out_pattern, read from the pinned comment of the harness lib (line 'repeats this list as a second filter')."""
    for ln in open(os.path.join(ROOT, H, "k317-harness-lib.R"), encoding="utf-8"):
        if "repeats this list as a second filter:" in ln:
            pat = ln.split("second filter:", 1)[1].strip()
            if pat:
                return pat
    refuse("the allowlist out_pattern is not pinned in k317-harness-lib.R")

def only_token(j, inject=None):
    (_, _, _, _, _, _, units, opts, n2, dB, rep, *_rest) = j
    s = f"counted;units={units};opts={opts}"
    if n2: s += f";n2={n2}"
    if dB: s += f";designb={dB}"
    if rep: s += f";replica={rep}"
    bd, bdn2, _ = bd_of(j)
    if bd: s += f";bd={bd}"
    if bdn2: s += f";bdn2={bdn2}"
    wx = wx_of(j)[0]
    if wx: s += f";wx={wx}"
    if inject == "unknown_token": s += ";batch=none"
    return s

def refusal_only(groups):
    """U-08 (declaration 1.3): a qpair or lipid_s3 batch group runs its two batch options and no none (BD)."""
    u = groups.get("units", [""])
    return len(u) == 1 and re.match(r"^(re:\^)?(qpair|lipid_s3)-", u[0]) is not None

def check_only(only):
    keys = [t.split("=")[0] for t in only.split(";")]
    bad = [k for k in keys if k not in GROUP_TOKENS]
    if bad: refuse(f"unknown token(s) {bad}: counted.R parses only {list(GROUP_TOKENS)}")
    groups = {t.split("=")[0]: t.split("=", 1)[1].split(",") for t in only.split(";") if "=" in t}
    for g in ("opts", "n2", "designb", "bd", "bdn2", "wx"):
        if g in groups and "none" not in groups[g] and not (g in ("bd", "bdn2") and refusal_only(groups)): refuse(f"group {g} lacks none")

def sizing(j):
    measured_s, frac, prep, score_s = j[11], j[12], j[13], j[14]
    cf = bd_of(j)[2]      # the design BD cells added by 0.9.2 (BD_PLAN)
    scaled = (measured_s / 60.0 - prep) * frac * cf + prep           # minutes: the fixed part stays, the cells scale
    trig = 1.5 * scaled + 10
    timeout = math.ceil(1.5 * scaled) + 10
    score_min = score_s / 60.0 * frac * cf
    score_t = min(90, max(30, math.ceil(score_min * 3) + 10))
    return dict(scaled_minutes=round(scaled, 1), split_trigger_value=round(trig, 1), split_trigger_limit=TIMEOUT_CAP, timeout_minutes=timeout,
                score_timeout_minutes=score_t, fraction=round(frac, 3), bd_cell_factor=round(cf, 3))

def request(name, scripts, pkg, l0, inject=None):
    d = {"requested_by": f"{'KIT-317 0.9.2' if name.startswith('k317') else 'KIT-295 third run'} {'L0 ' if l0 else ''}request {name}; not pushed until the freeze and the coordinator's word", "package_commit": pkg, "base_commit": "none", "tools_ref": "",
         "tests": [], "shards": 1, "file_timeout_minutes": 45, "file_timeouts": {}, "extra_packages": ["sva", "lme4", "qvalue"], "env": {}, "check": False,
         "scripts": scripts, "fetch_refs": [], "blas": "reference", "os": "ubuntu-22.04"}
    return d

def validate(d, l0):
    """The refusals of audit section 4 items 3, 4, 6, 7 on one generated request."""
    tot = 15
    for s in d["scripts"]:
        if NETWORK_SCRIPTS.search(s["path"]): refuse(f"{s['path']} is a 0.9.1 network script (L-04)")
        if s["path"] not in ALLOWED_SCRIPTS: refuse(f"{s['path']} is not a counted-run script")
        if any("K317_ALLOW_DOWNLOAD" in k for k in s.get("env", {})) or "K317_ALLOW_DOWNLOAD" in d.get("env", {}): refuse("K317_ALLOW_DOWNLOAD is never set")
        if s["path"] == SCORE_JOB and l0 and s["env"].get("K295_SCORER") != "schema-check": refuse("an ordinary score-job.R is not part of an L0 request (M-02); only the sealed schema-check is")
        if s["path"] == BLIND and l0 and not re.fullmatch(r"[0-9a-f]{64}", s["env"].get("K317_MAP_SHA256", "")): refuse("an L0 blind-compare step carries the pinned map sha256 (K317_MAP_SHA256)")
        if s["path"] == COUNTED:
            check_only(s["args"][6])
            if l0 and s["env"].get("K317_L0") != "1": refuse("an L0 request sets K317_L0=1")
            if l0 and s["env"].get("K295_SCORER") != "schema-check": refuse("an L0 counted script runs the sealed schema-check (K295_SCORER=schema-check)")
            if l0 and s["out_pattern"] != l0_out_pattern(): refuse("an L0 request carries the pinned allowlist out_pattern")
        if s["timeout_minutes"] > TIMEOUT_CAP: refuse(f"timeout {s['timeout_minutes']} exceeds {TIMEOUT_CAP}: split the request")
        tot += s["timeout_minutes"]
    if tot > JOB_CAP: refuse(f"script + score + set-up = {tot} minutes exceeds {JOB_CAP}")
    return tot

def git_hash(path):
    return subprocess.run(["git", "hash-object", os.path.join(ROOT, path)], capture_output=True, text=True, check=True).stdout.strip()

def run_checks(files, plan_files):
    """Both plan checks by full path, before anything is written (audit item 1, L-07). `--skip-r-checks` (no R on this machine) skips them and says so in each record; the
    checks then run where R is (the harness test that regenerates the requests, on a runner)."""
    if SKIP_R_CHECKS: return
    rscript = os.environ.get("RSCRIPT", "Rscript")
    r = subprocess.run([rscript, "--vanilla", PLAN_CHECK_HARNESS, "requests"] + files, cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0: refuse("harness plan check (requests) refused: " + r.stdout.strip()[:300])
    if plan_files:
        r = subprocess.run([rscript, "--vanilla", PLAN_CHECK_HARNESS, "plan"] + plan_files, cwd=ROOT, capture_output=True, text=True)
        if r.returncode != 0: refuse("harness plan check (plan) refused: " + r.stdout.strip()[:300])
    # N-03: the scorer's plan check is not run on skeletons (it cannot fail there); it runs in the job on the real plan (counted.R, --files semantics) and score-job.R refuses on its rows

def skeleton_plan(name, jobs, path):
    """A dry plan of the cells a request will run (columns of plan-format.md that the two checks read); no file or truth is touched."""
    cols = ["run", "option", "baseline_run", "set", "unit", "variant", "design", "option_class", "supplied_controls_file", "controls_untested", "controls_tested_label",
            "null_error_summary", "batch_in_model", "split_pair", "truth_modes", "truth_frame_rules", "pair_group", "truth_dir", "truth_ids", "replica"]
    rows = []
    for ji, j in enumerate(jobs):
        units = {"r6b": ["H1a", "H1b"]}.get(j[0][:3], ["u1"])
        for u in units:
            for variant, opts in (("N1", j[7]), ("N2", j[8])):
                if not opts: continue
                for o in opts.split(","):
                    run = f"{name}-{ji}-{u}@{o}" + ("" if variant == "N1" else "@N2")
                    base = f"{name}-{ji}-{u}@none" + ("" if variant == "N1" else "@N2")
                    rows.append({"run": run, "option": o, "baseline_run": base, "set": j[0], "unit": u, "variant": variant, "design": "A", "option_class": "",
                                 "supplied_controls_file": "k317-skeleton-key-list.txt" if o == "supplied_controls" else "",
                                 "controls_untested": "TRUE" if o == "supplied_controls" else "FALSE", "controls_tested_label": "FALSE", "null_error_summary": "TRUE",
                                 "batch_in_model": "FALSE", "split_pair": u[:-1] if re.match(r"^H[0-9]+[ab]$", u) else "", "truth_modes": "", "truth_frame_rules": "",
                                 "pair_group": "", "truth_dir": "", "truth_ids": "", "replica": "TRUE" if (j[10] and o in ("none",) + tuple(j[10].split(","))) else "FALSE"})
    for ji, j in enumerate(jobs):      # the design BD cells (declaration 1.3): baseline = the BD none of the unit and variant; a refusal-only group has none, so its baseline is design A's none
        units = {"r6b": ["H1a", "H1b"]}.get(j[0][:3], ["u1"])
        bd, bdn2, _ = bd_of(j)
        for u in units:
            for variant, opts in (("N1", bd), ("N2", bdn2)):
                if not opts or "none" not in opts.split(","): continue      # a refusal-only group (no none (BD)) writes no plan row: its cells are expected to end refused, never scored
                vs = "" if variant == "N1" else "@N2"
                for o in opts.split(","):
                    base = f"{name}-{ji}-{u}@none@BD{vs}"
                    rows.append({"run": f"{name}-{ji}-{u}@{o}@BD{vs}", "option": o, "baseline_run": base, "set": j[0], "unit": u, "variant": variant, "design": "BD", "option_class": "",
                                 "supplied_controls_file": "", "controls_untested": "FALSE", "controls_tested_label": "FALSE", "null_error_summary": "TRUE",
                                 "batch_in_model": "TRUE" if o in ("batch_in_model", "groups_all_features_batch") else "FALSE", "split_pair": u[:-1] if re.match(r"^H[0-9]+[ab]$", u) else "",
                                 "truth_modes": "", "truth_frame_rules": "", "pair_group": "", "truth_dir": "", "truth_ids": "", "replica": "TRUE" if (j[10] and o == "none") else "FALSE"})
    for ji, j in enumerate(jobs):      # the Wilcoxon supplementary cells (variant WX): their own none is their baseline
        wx = wx_of(j)[0]
        if not wx: continue
        for o in wx.split(","):
            run = f"{name}-{ji}-u1@{o}@WX"
            rows.append({"run": run, "option": o, "baseline_run": run, "set": j[0], "unit": "u1", "variant": "WX", "design": "A", "option_class": "",
                         "supplied_controls_file": "", "controls_untested": "FALSE", "controls_tested_label": "FALSE", "null_error_summary": "TRUE",
                         "batch_in_model": "FALSE", "split_pair": "", "truth_modes": "", "truth_frame_rules": "", "pair_group": "", "truth_dir": "", "truth_ids": "", "replica": "FALSE"})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)

L0_CEILING_CORE_H = 29.5      # VAL-610 (U-09): the final projection at the r0.5 re-pin (694cc9326), 26.8 core-h (402 min, 15 cells), x 1.1 = 29.5 (29.2 at the 61a21c02 re-pin: 26.5 core-h, 398 min; 26 at DISPATCH-STATE 2026-12-05, 12 in 8.1 (h))
L0_CEILING_DECISION = "VAL-610: L0 ceiling = final projection 26.8 core-h x 1.1 = 29.5 (r0.5 re-pin 694cc9326)"
# Open at the KIT-314 landing (audit Addendum 6 of AUDIT-KIT-317-harness-impl-20261205.md; coordinator rulings recorded with them)
S3_OPEN_ITEMS = [
    "Landing pass at the KIT-314 landing (v0.9-staging 61a21c02, merge 9c44a281) DONE: U-01 raw arms for batch_in_model and groups_all_features_batch (k295Arm), U-03 applied ruv_design checked against the requested option (k295DesignReset: invalid_option_reset, never scored, exit and outcome both invalid_option_reset), U-05 replica-check gate, U-08 refusal-only bd groups omit none (BD) (declaration 1.3 gives them 2 cells), U-09 L0 ceiling = VAL-610 (26.5 core-h x 1.1 = 29.2), U-10 l0-cells.tsv read with git show at a real package commit, W-01 and W-03 fixtures, counted-job BD tokens and sizing (BD_PLAN)",
    "r0.5 re-pin DONE (package commit 694cc9326: KIT-316, KIT-320 and KIT-321 merged, KIT-318 and KIT-313 head B landed): H-01 map b drops call_counts on the ten transcriptomics legacy pairs, H-02 pattern row ruv_factors_follow_groups, H-03 l0-quartet-batch-refusal unit, L0 ceiling 29.5 (projection 26.8, 402 min); still to come: the 7 frame digests and 4 trx norm UI checks that KIT-314 changed stay for the VAL-410 re-record (VAL-629); the 8.1 (j) sha256s at the freeze commit",
]
L0_STOP_NOTE = "whichever binds first: the L0 cap (VAL-610: the final projection x 1.1 = L0_CEILING_CORE_H, 29.5 at the r0.5 re-pin 694cc9326) or the per-job 1.5 x rule"
L0_PROVISIONAL = "the S3 cells (design BD: the TMT, SEQC, qpair and lipid_s3 batch cells), their maps and the projection are final at the r0.5 re-pin (KIT-314 landed, VAL-629; KIT-316, KIT-320 and KIT-321 merged, package commit 694cc9326); a later change needs a recorded re-pin"
L0_JOB_OVERHEAD_MIN = 15      # run-tests set-up with the cache restore, per job
L0_SCORE_MIN = 5

L0_CELLS = os.path.join(HERE, "l0-cells.tsv")      # KIT-295 run 3: --l0-cells names the run's own cell list (the pinned 0.9.2 one stays the default)

def l0_cells_bytes(commit=None):
    """U-10: the bytes of l0-cells.tsv; with a real --package-commit they are `git show <commit>:<path>` (refused when untracked there), otherwise the working tree."""
    if commit and re.fullmatch(r"[0-9a-f]{7,40}", commit):
        raw = git_show(commit, os.path.relpath(L0_CELLS, ROOT))
        if raw is None: refuse("l0-cells.tsv is not tracked at the package commit")
        return raw
    with open(L0_CELLS, "rb") as fh: return fh.read()

def l0_rows(commit=None):
    import io
    return list(csv.DictReader(io.StringIO(l0_cells_bytes(commit).decode(), newline=""), delimiter="\t"))

def l0_only(r):
    s = ("counted;" if r["counted"] == "TRUE" else "") + f"units={r['units']};opts={r['opts']}"
    if r["n2"]: s += f";n2={r['n2']}"
    if r["designb"]: s += f";designb={r['designb']}"
    if r.get("bd"): s += f";bd={r['bd']}"
    if r.get("bdn2"): s += f";bdn2={r['bdn2']}"
    if r.get("wx"): s += f";wx={r['wx']}"
    return s

def l0_est_check(rows):
    """U-09: a row with a cell factor records its base est_min and its cell counts; est_min is the rounded product."""
    for r in rows:
        if r.get("cells_before"):
            if round(float(r["base_est_min"]) * int(r["cells_after"]) / int(r["cells_before"])) != round(float(r["est_min"])): refuse(f"est_min of {r['l0_id']} is not base_est_min x cells_after / cells_before")

def l0_map_check(path, job_rows):
    """The pinned map of one job: every l0_key must name a unit of that job's cells, and every resolved cell of the job must be in at least one pair."""
    with open(path, newline="") as fh: m = list(csv.DictReader(fh, delimiter="\t"))
    need = {"pair_id", "kind", "l0_key", "ref_key", "fields"}
    if not m or not need <= set(m[0].keys()): refuse("an l0 map lacks a required column")
    units = {r["units"] for r in job_rows if r["resolved"] == "TRUE"}
    covered = set()
    for x in m:
        k = x["l0_key"].split("|")
        if len(k) != 6 or k[1] not in units: refuse(f"an l0 map names a cell outside its job: {x['pair_id']}")
        covered.add(k[1])
    if covered != units: refuse(f"an l0 map covers no pair for the cell(s): {sorted(units - covered)}")

def git_show(commit, rel):
    """The bytes of <rel> at <commit>, or None (Q-05: a map is judged at the package commit, not in the working tree)."""
    g = subprocess.run(["git", "show", f"{commit}:{rel}"], cwd=ROOT, capture_output=True)
    return g.stdout if g.returncode == 0 else None

def pinned_maps(map_dir, commit=None):
    """job -> (path, sha256, pairs) from <map_dir>/l0-maps.sha256; each map must exist, match its pinned hash and be tracked in git at the package root (P-02, P-04).
    With a real --package-commit the hash and the tracking are checked on `git show <commit>:<path>` (Q-05); with the placeholder, on the working tree."""
    import hashlib
    at_commit = bool(commit) and re.fullmatch(r"[0-9a-f]{7,40}", commit) is not None
    pf = os.path.join(map_dir, "l0-maps.sha256")
    if at_commit:
        raw = git_show(commit, os.path.relpath(pf, ROOT))
        if raw is None: refuse("l0-maps.sha256 is not tracked at the package commit")
        lines = raw.decode().splitlines()
    else:
        if not os.path.isfile(pf): refuse("no l0-maps.sha256 in the map folder")
        lines = open(pf).read().splitlines()
    out = {}
    for ln in lines:
        if not ln.strip(): continue
        job, h, n = ln.split("\t")
        path = os.path.join(map_dir, f"l0-map-{job}.tsv")
        rel = os.path.relpath(path, ROOT)
        if at_commit:
            blob = git_show(commit, rel)
            if blob is None: refuse(f"the map of job {job} is not tracked at the package commit")
            if hashlib.sha256(blob).hexdigest() != h: refuse(f"the map of job {job} differs from its pinned sha256 at the package commit")
        else:
            if not os.path.isfile(path): refuse(f"the map of job {job} is absent")
            if sha256_file(path) != h: refuse(f"the map of job {job} differs from its pinned sha256")
            g = subprocess.run(["git", "rev-parse", "--is-inside-work-tree"], cwd=ROOT, capture_output=True, text=True)
            if g.returncode == 0 and subprocess.run(["git", "ls-files", "--error-unmatch", rel], cwd=ROOT, capture_output=True).returncode != 0:
                refuse(f"the map of job {job} is not tracked in git")
        out[job] = (rel, h, int(n))
    return out

def sha256_file(path):
    import hashlib
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def build_l0(a, work):
    """N-04: the 8.1 L0: the pinned cell list, a projection against the L0 ceiling (VAL-610) and a stop rule, sealed schema-check, blind-compare with the pinned map. Not the 17 counted jobs."""
    if not a.baseline_root or not a.manifest_sha256: refuse("an L0 request needs --baseline-root and --manifest-sha256 (8.1 (d))")
    bm = os.path.join(ROOT, a.baseline_root, "manifest.tsv")
    if not os.path.isfile(bm): refuse("the baseline root has no manifest.tsv (8.1 (d), S16)")
    man_sha = sha256_file(bm)
    if man_sha != a.manifest_sha256: refuse("the sha256 of the baseline manifest.tsv differs from --manifest-sha256")
    rows = l0_rows(a.package_commit)
    l0_est_check(rows)
    res = [r for r in rows if r["resolved"] == "TRUE"]; unres = [r for r in rows if r["resolved"] != "TRUE"]
    jobs = collections.OrderedDict()
    for r in rows: jobs.setdefault(r["job"], []).append(r)
    maps = pinned_maps(os.path.abspath(a.l0_map_dir) if a.l0_map_dir else HERE, a.package_commit)
    if set(maps) != set(jobs): refuse("the pinned maps do not cover exactly the L0 jobs")
    for jb, v in jobs.items(): l0_map_check(os.path.join(ROOT, maps[jb][0]), v)
    total_min = sum(sum(float(r["est_min"]) for r in v) + L0_JOB_OVERHEAD_MIN + L0_SCORE_MIN for v in jobs.values())
    core_h = total_min * 4 / 60
    ceiling = 12.0 if a.inject == "over_ceiling" else L0_CEILING_CORE_H      # the hidden fault makes the gate testable
    with open(os.path.join(work, "l0-projection.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["l0_id", "job", "est_min", "resolved"])
        for r in rows: w.writerow([r["l0_id"], r["job"], r["est_min"], r["resolved"]])
        w.writerow(["PROJECTION", "", round(total_min, 1), f"{core_h:.1f} core-h against {L0_CEILING_CORE_H:g} ({L0_CEILING_DECISION})"])
        w.writerow(["PROVISIONAL", "", "", L0_PROVISIONAL])
        for jb, v in jobs.items():
            pm = sum(float(r["est_min"]) for r in v) + L0_JOB_OVERHEAD_MIN + L0_SCORE_MIN
            w.writerow([f"STOP-RULE job {jb}", jb, round(pm, 1), f"cancelled by the coordinator if the run exceeds {1.5 * pm:.0f} min (1.5 x projected); {L0_STOP_NOTE}"])
        w.writerow(["STOP-RULE total", "", "", f"the coordinator cancels any L0 request still running once the cumulative L0 core-h across requests reaches {L0_CEILING_CORE_H:g}; {L0_STOP_NOTE} (Q-03, coordinator decision 2026-12-05)"])
    with open(os.path.join(work, "l0-open.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["l0_id", "note"])
        for r in unres: w.writerow([r["l0_id"], r["note"]])
    if core_h > ceiling and not a.accept_over_ceiling:
        refuse(f"the L0 projection is {core_h:.1f} core-h, above the {ceiling:g} core-h ceiling (8.1 (b), (h)): a recorded decision precedes the send; rerun with --accept-over-ceiling once recorded")
    reqs = {}
    for jb, v in jobs.items():
        rq = f"{a.prefix}-l0-{jb}"; scripts = []
        for i, r in enumerate([x for x in v if x["resolved"] == "TRUE"]):
            env = {"OMP_NUM_THREADS": "1", "K317_L0": "1", "K295_SCORER": "schema-check"}
            if a.inject == "allow_download": env["K317_ALLOW_DOWNLOAD"] = "1"
            to = math.ceil(1.5 * float(r["est_min"])) + 10
            scripts.append({"path": COUNTED, "args": [r["family"], r["kit"], r["route"], "-", r["extra"], f"{rq}-{i + 1}", l0_only(r)], "env": env, "out": f"{rq}-{i + 1}",
                            "out_pattern": l0_out_pattern(), "timeout_minutes": to})
        scripts.append({"path": SCORE_JOB, "args": [f"{rq}-schema"], "env": {"OMP_NUM_THREADS": "1", "K317_L0": "1", "K295_SCORER": "schema-check"}, "out": f"{rq}-schema",
                        "out_pattern": l0_out_pattern(), "timeout_minutes": 30})
        if a.inject == "l0_score": scripts[-1]["env"]["K295_SCORER"] = "score"
        scripts.append({"path": BLIND, "args": [f"{rq}-blind", a.baseline_root, a.manifest_sha256, maps[jb][0]], "env": {"OMP_NUM_THREADS": "1", "K317_MAP_SHA256": maps[jb][1]}, "out": f"{rq}-blind",
                        "out_pattern": l0_out_pattern(), "timeout_minutes": 10})
        d = request(rq, scripts, a.package_commit, True, a.inject)
        d["_job_minutes"] = validate(d, True)
        reqs[rq] = d
    return reqs, dict(l0_cells_sha256=__import__("hashlib").sha256(l0_cells_bytes(a.package_commit)).hexdigest(), l0_provisional=L0_PROVISIONAL, map_sha256_by_job={jb: maps[jb][1] for jb in maps}, stop_rule=f"cancel a request whose run exceeds 1.5 x its projected minutes, or any request still running once the cumulative L0 core-h reaches {L0_CEILING_CORE_H:g}; {L0_STOP_NOTE}", baseline_manifest_sha256=man_sha, l0_ceiling_decision=L0_CEILING_DECISION, projection_core_h=round(core_h, 1), open_cells=[r["l0_id"] for r in unres])

def build_counted(a, work):
    prefix = a.prefix
    by_req = collections.OrderedDict()
    for j in JOBS: by_req.setdefault(j[0], []).append(j)
    if len(by_req) != 18: refuse(f"the plan has 18 jobs, got {len(by_req)}")      # 17 in 0.9.2; r4a is two requests here
    reqs, plans, sizing_rows = {}, {}, []
    for name, jobs in by_req.items():
        rq = f"{prefix}-{name}"
        scripts = []
        for i, j in enumerate(jobs):
            sz = sizing(j)
            if a.inject == "oversize": sz["timeout_minutes"] = 300
            if sz["split_trigger_value"] > TIMEOUT_CAP: refuse(f"{name}: 1.5 x scaled + 10 = {sz['split_trigger_value']} exceeds {TIMEOUT_CAP}: split the job")
            env = {"OMP_NUM_THREADS": "1", "K295_SCORER": "score"}
            if a.inject == "allow_download": env["K317_ALLOW_DOWNLOAD"] = "1"
            scripts.append({"path": COUNTED, "args": [j[2], j[3], j[4], "-", j[5], f"{rq}-{i + 1}", only_token(j, a.inject)], "env": env, "out": f"{rq}-{i + 1}",
                            "out_pattern": "\\.(tsv|gz|json|txt|md|log)$", "timeout_minutes": sz["timeout_minutes"]})
            sizing_rows.append(dict(request=rq, script=i + 1, **sz, margin=round(sz["timeout_minutes"] / sz["scaled_minutes"], 2), replica=j[10] or ""))
            if sz["timeout_minutes"] < MARGIN * sz["scaled_minutes"]: refuse(f"{name}: margin below {MARGIN}")
        if a.inject == "network_script": scripts.insert(0, {"path": KIT + "/kit-295/lifecycle.R", "args": [], "env": {}, "out": "x", "out_pattern": ".*", "timeout_minutes": 10})
        st = max(sizing(j)["score_timeout_minutes"] for j in jobs)
        scripts.append({"path": SCORE_JOB, "args": [f"{rq}-score"], "env": {"OMP_NUM_THREADS": "1", "K295_SCORER": "score"}, "out": f"{rq}-score",
                        "out_pattern": "\\.(tsv|gz|json|txt|md|log)$", "timeout_minutes": st})
        d = request(rq, scripts, a.package_commit, False, a.inject)
        d["_job_minutes"] = validate(d, False)
        reqs[rq] = d
        sk = os.path.join(work, "plans", f"{rq}.skeleton.tsv"); skeleton_plan(rq, jobs, sk)
        if a.inject == "missing_baseline":
            t = open(sk).read().split("\n"); cols = t[0].split("\t"); bi = cols.index("baseline_run")
            r1 = t[1].split("\t"); r1[bi] = "k317-absent@none"; t[1] = "\t".join(r1); open(sk, "w").write("\n".join(t))
        plans[rq] = sk
    with open(os.path.join(work, "sizing.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sizing_rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(sizing_rows)
    return reqs, plans

def main(argv=None):
    global ROOT, SKIP_R_CHECKS, L0_CELLS
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--package-commit", default="<FREEZE-COMMIT>"); ap.add_argument("--l0", action="store_true")
    ap.add_argument("--workflow-blob", default="d7d75265"); ap.add_argument("--prefix", default="k317", help="request name prefix (the third run uses k295r3)"); ap.add_argument("--root", default=".")
    ap.add_argument("--workflow-file", default="", help="the executed run-tests.yml; its git blob must start with --workflow-blob")
    ap.add_argument("--l0-map-dir", default="", help="folder of l0-map-<job>.tsv and l0-maps.sha256 (default: the harness folder)"); ap.add_argument("--baseline-root", default=""); ap.add_argument("--l0-cells", default="", help="the L0 cell list (default: the harness l0-cells.tsv)"); ap.add_argument("--manifest-sha256", default="")
    ap.add_argument("--skip-r-checks", action="store_true", help="no Rscript here: skip both plan checks and record that"); ap.add_argument("--accept-over-ceiling", action="store_true", help="only after the recorded decision of 8.1 (b)")
    ap.add_argument("--inject", default="", help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    ROOT = os.path.abspath(a.root)
    SKIP_R_CHECKS = a.skip_r_checks
    if a.l0_cells: L0_CELLS = os.path.abspath(os.path.join(ROOT, a.l0_cells))
    if a.inject == "bd_token": a.inject = "unknown_token"
    outdir = os.path.abspath(a.out)
    if os.path.exists(outdir) and (not os.path.isdir(outdir) or os.listdir(outdir)): refuse("--out exists and is not empty")      # N-08
    os.makedirs(os.path.dirname(outdir), exist_ok=True)
    import tempfile, shutil
    work = tempfile.mkdtemp(prefix=".k317-gen-", dir=os.path.dirname(outdir))
    try:
        for sub in ("requests", "records", "plans"): os.makedirs(os.path.join(work, sub))
        blob = a.workflow_blob
        if a.workflow_file:
            got = subprocess.run(["git", "hash-object", a.workflow_file], capture_output=True, text=True, check=True).stdout.strip()
            if not got.startswith(blob): refuse(f"the workflow blob {got[:8]} differs from the pinned {blob}")
        extra_rec = {}
        if a.l0:
            reqs, extra_rec = build_l0(a, work); plans = {}
        else:
            reqs, plans = build_counted(a, work)
        files = []
        for rq, d in reqs.items():
            d = {k: v for k, v in d.items() if k != "_job_minutes"}
            fp = os.path.join(work, "requests", f"{rq}.json"); json.dump(d, open(fp, "w"), indent=2); files.append(fp)
        run_checks(files, list(plans.values()))
        hashes = {p: git_hash(p) for p in PINNED + [H + "/l0-cells.tsv"] if os.path.exists(os.path.join(ROOT, p))}
        for rq, d in reqs.items():
            rec = {"request": rq, "l0": a.l0, "package_commit": a.package_commit, "workflow_blob": a.workflow_blob, "instrument_git_blobs": hashes,
                   "sizing_rule": "split trigger 1.5 x scaled minutes + 10 > 280; every timeout <= 280 and >= 1.5 x scaled; script + score + 15 <= 345",
                   "job_timeout_sum_minutes": d["_job_minutes"], "plan_checks_run_at_generation": not a.skip_r_checks, "plan_checks": [PLAN_CHECK_HARNESS + " requests|plan", PLAN_CHECK_SCORER + " (in the job, --files semantics; score-job.R refuses on its rows)"],
                   "post_run_checks": ([H + "/k317-replica-check.R <job a out folder> <job b out folder> <out dir> (R6b job b replica rows: instrument condition, never reported)"] if rq.endswith("-b") and "r6b" in rq else []),
                   "open_items": S3_OPEN_ITEMS + ([L0_PROVISIONAL] if a.l0 else []), **extra_rec}
            json.dump(rec, open(os.path.join(work, "records", f"{rq}.record.json"), "w"), indent=2)
        if os.path.isdir(outdir): os.rmdir(outdir)
        os.rename(work, outdir)      # N-08: moved into place only after every check passed
        work = None
    finally:
        if work and os.path.isdir(work): shutil.rmtree(work, ignore_errors=True)
    print(f"requests {len(reqs)} written to {outdir}")

if __name__ == "__main__":
    try:
        main()
    except GeneratorRefusal as e:
        print("REFUSED:", e); sys.exit(1)
