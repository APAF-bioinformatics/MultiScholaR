# KIT-317 (audit section 4): the 0.9.2 counted-request generator. Replaces kit-295/make-counted-requests.py for 0.9.2: 17 jobs, token grammar
# of counted.R only, sizing asserted and recorded, both plan checks run by full path before anything is written, no 0.9.1 network scripts,
# no K317_ALLOW_DOWNLOAD, L0 requests per 8.1 (i), the workflow blob and the pinned instrument hashes recorded per request.
# Usage (package root): python3 <this file> --out <scratch dir> [--package-commit <sha>] [--l0] [--workflow-blob d7d75265]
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
          H + "/k317-harness-lib.R", PLAN_CHECK_HARNESS, PLAN_CHECK_SCORER, BLIND, H + "/k317-replica-check.R", H + "/k317-report-filter.R", H + "/k317-check-artifacts.R",
          KIT + "/kit-317/k317-cache-lib.R", KIT + "/kit-317/input-manifest.tsv"]
NETWORK_SCRIPTS = re.compile(r"(^|/)(lifecycle|fs-gate|fetch-check|prep-run|fr|dl-check|names-[A-Za-z0-9_.-]*|truth-16[03]-check|probe[A-Za-z0-9_.-]*)\.R$")
ALLOWED_SCRIPTS = {COUNTED, SCORE_JOB, BLIND}
GROUP_TOKENS = ("counted", "units", "opts", "n2", "designb", "replica", "bd", "bdn2")   # = K317_ONLY_TOKENS of the harness lib (the fixture ties them)
SETUP_MIN, SCORE_FIXED = 15, 15      # runner set-up allowance (cache restore included) in the 345 rule
TIMEOUT_CAP, JOB_CAP, MARGIN = 280, 345, 1.5
FULL = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,supplied_controls,none"
NOSUP = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,none"
LIMPA = "legacy_covariates,legacy_correction,groups_all_features,first_pass_nulls,supplied_controls,none"
H_EXTRA = "sets=A15,C,H;c_levels=0,2;c_n=10"
# One row per counted script: job, ticket, family, kit number, route, extra, units token, opts, n2, designb, replica, measured script seconds of the
# 0.9.1 request (sealed rehearsal), fraction of the 0.9.1 request's cells the script runs, prep minutes (fixed part), measured score seconds, original request
JOBS = [
 ("r1a-dia", "KIT-296", "proteomics", "160", "prot_dia", "datasets=p15", "p15-full", FULL, "", "", "", 3832, 1.0, 12, 33),
 ("r1b-limpa", "KIT-296", "proteomics", "160", "prot_dia_limpa", "datasets=p15", "p15-full", LIMPA, "", "", "", 4244, 1.0, 12, 60),
 ("r2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq", "datasets=cox", "cox-full", FULL, "", "", "", 1132, 1.0, 6, 109),
 ("r2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq_fragpipe", "datasets=ion1", "ion1-full", FULL, "", "", "", 1648, 1.0, 6, 109),
 ("r2-lfq-tmt", "KIT-296", "proteomics", "162", "prot_tmt", "datasets=tmt", "R0-full", FULL, "", "", "", 1271, 1.0, 8, 109),
 ("r3-tmt-tech", "KIT-296", "proteomics", "162", "prot_tmt", "datasets=tmt_tech", "tmt_tech-full", "technical_replicates,none", "", "", "", 1270, 1.0, 8, 60),
 ("r4a-trx-quartet-bal-pairs", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^(qbal|qpair-)", NOSUP, "", "", "", 5291, 1.0, 8, 1563),
 ("r4b-trx-quartet-batch", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^qbatch-", NOSUP, "", "", "", 5638, 1.0, 8, 1203),
 ("r5a-trx-airway-seqc", "KIT-297", "transcriptomics", "168", "trx_screen", "-", "airway-full", NOSUP, "", "", "", 218, 1.0, 2, 732),
 ("r5a-trx-airway-seqc", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=seqc", "re:^seqc", FULL, "", "", "", 2183, 1.0, 8, 732),
 ("r5b-trx-schurch", "KIT-297", "transcriptomics", "163", "trx_screen", "datasets=schurch_full,schurch_n6", "re:^schurch", NOSUP, "", "", "", 1345, 1.0, 8, 364),
 ("r6a-metab-a15-c0", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^(A15|C0_)", FULL, "", "technical_replicates,none", "", 4379, 1.0, 4, 97),
 ("r6b-metab-h-a", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^H[0-9]+[ab]$", "legacy_automatic,legacy_manual,supplied_controls,none", "", "", "", 6546, 4 / 6, 4, 144),
 ("r6b-metab-h-b", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^H[0-9]+[ab]$", "groups_all_features,first_pass_nulls,none", "", "", "none", 6546, 3 / 6, 4, 144),
 ("r6c-metab-c2", "KIT-298", "metabolomics", "166", "metab_lc", H_EXTRA, "re:^C2_", FULL, "", "technical_replicates,none", "", 2262, 1.0, 4, 50),
 ("r7a-lipid-s0", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s0,lipid_s1", "re:^lipid_s0-", FULL, NOSUP, "", "", 9123, 0.5, 5, 118),
 ("r7b-lipid-s1", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s0,lipid_s1", "re:^lipid_s1-", FULL, NOSUP, "", "", 9123, 0.5, 5, 118),
 ("r8a-lipid-s2", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s2,lipid_s3", "re:^lipid_s2-", FULL, NOSUP, "", "", 11156, 0.5, 5, 143),
 ("r8b-lipid-s3", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_s2,lipid_s3", "re:^lipid_s3-", FULL, NOSUP, "", "", 11156, 0.5, 5, 143),
 ("r9-lipid-full", "KIT-299", "lipidomics", "165", "lipid_canonical", "datasets=lipid_full", "re:^lipid_full-", FULL, NOSUP, "", "", 2216, 1.0, 5, 104),
]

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
    if inject == "unknown_token": s += ";batch=none"
    return s

def check_only(only):
    keys = [t.split("=")[0] for t in only.split(";")]
    bad = [k for k in keys if k not in GROUP_TOKENS]
    if bad: refuse(f"unknown token(s) {bad}: counted.R parses only {list(GROUP_TOKENS)}")
    groups = {t.split("=")[0]: t.split("=", 1)[1].split(",") for t in only.split(";") if "=" in t}
    for g in ("opts", "n2", "designb", "bd", "bdn2"):
        if g in groups and "none" not in groups[g]: refuse(f"group {g} lacks none")

def sizing(j):
    measured_s, frac, prep, score_s = j[11], j[12], j[13], j[14]
    scaled = (measured_s / 60.0 - prep) * frac + prep           # minutes: the fixed part stays, the cells scale
    trig = 1.5 * scaled + 10
    timeout = math.ceil(1.5 * scaled) + 10
    score_min = score_s / 60.0 * frac
    score_t = min(90, max(30, math.ceil(score_min * 3) + 10))
    return dict(scaled_minutes=round(scaled, 1), split_trigger_value=round(trig, 1), split_trigger_limit=TIMEOUT_CAP, timeout_minutes=timeout,
                score_timeout_minutes=score_t, fraction=round(frac, 3))

def request(name, scripts, pkg, l0, inject=None):
    d = {"requested_by": f"KIT-317 0.9.2 {'L0 ' if l0 else ''}request {name}; not pushed until the freeze and the coordinator's word", "package_commit": pkg, "base_commit": "none", "tools_ref": "",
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
    """Both plan checks by full path, before anything is written (audit item 1, L-07)."""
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
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)

L0_CEILING_CORE_H = 26.0      # DISPATCH-STATE 2026-12-05, L0 ceiling 26 (coordinator budget decision; was 12 in 8.1 (h))
L0_CEILING_DECISION = "DISPATCH-STATE 2026-12-05, L0 ceiling 26"
# Open at the KIT-314 landing (audit Addendum 6 of AUDIT-KIT-317-harness-impl-20261205.md; coordinator rulings recorded with them)
S3_OPEN_ITEMS = [
    "U-01: no arm exists for batch_in_model and groups_all_features_batch (k295Arm stops on them; msrval valArmRuvDesign refuses both): at the landing write raw arms list(options = MultiScholaR.ruv_design_panel TRUE, overrides = the norm-prefix ruv_design, design_overrides) with the ruv head expectation, per route family, from the landed option ids; fixture: k295Arm returns an arm for both ids on each family",
    "U-03 (coordinator ruling): every batch arm checks the applied ruv_design against the requested option after the norm step; a mismatch makes the cell invalid_option_reset, never scored and reported; the expected refusal for qpair and lipid_s3 is observed as the GUI closure or reset, not as a completed cell (the class from omicBatchDeclaration() on the saved design, inestimable_pairs computed by the runner; message pattern added to message-patterns.tsv and re-pinned)",
    "U-05: the report filter requires a passing k317-replica-check.R result (done in the S3 repair pass, k317_report_filter_replica_unchecked); at the landing add the bd/bdn2 tokens with none (BD) to both R6b jobs so the job-a twin exists",
    "U-08: settle at the landing against declaration 1.3: either count the 32 refusal-only none (BD) cells in 1.3 and 7.1, or let a refusal-only bd group omit none in the generator and the request check",
    "U-09 (coordinator ruling): the stop rule is whichever binds first, the VAL-610 total cap or the per-job 1.5 x rule; at the re-pin set L0_CEILING_CORE_H and L0_CEILING_DECISION to the VAL-610 value (final projection x 1.1); the base est_min and the cell counts of each scaled row are in l0-cells.tsv (base_est_min, cells_before, cells_after) and est_min is checked against them",
    "U-10: l0_rows() and l0_cells_sha256 read l0-cells.tsv from the working tree: at the landing read it with git show <package-commit>:<path> (or refuse when the working-tree copy differs) as the maps are",
    "the design BD cells of the 17 counted jobs and their sizing wait for KIT-314 to land (N-10)",
    "Addendum 6 section A6.5 (landing): re-read KIT-314 at the landed commit; the A6.3 (c) real-GUI batch check before L0; technical-replicate availability; the 8.1 (j) sha256s; VAL-610 campaign-ceiling rise; fixtures failing first: the original design step runs last (W-01), l0_est_check, the whichever-binds-first text and a metab_lc per-assay route (W-03)",
]
L0_STOP_NOTE = "whichever binds first: the campaign total cap (VAL-610: the final projection x 1.1, set at the re-pin; until then the L0 cap, L0_CEILING_CORE_H = 26) or the per-job 1.5 x rule"
L0_PROVISIONAL = "the S3 cells (design BD: the TMT, SEQC, qpair and lipid_s3 batch cells), their maps and the projection are provisional until KIT-314 lands; final re-pin on the landed commit"
L0_JOB_OVERHEAD_MIN = 15      # run-tests set-up with the cache restore, per job
L0_SCORE_MIN = 5

def l0_rows():
    with open(os.path.join(HERE, "l0-cells.tsv"), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def l0_only(r):
    s = ("counted;" if r["counted"] == "TRUE" else "") + f"units={r['units']};opts={r['opts']}"
    if r["n2"]: s += f";n2={r['n2']}"
    if r["designb"]: s += f";designb={r['designb']}"
    if r.get("bd"): s += f";bd={r['bd']}"
    if r.get("bdn2"): s += f";bdn2={r['bdn2']}"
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
    """N-04: the 8.1 L0: the pinned cell list, a projection against the 26 core-h ceiling and a stop rule, sealed schema-check, blind-compare with the pinned map. Not the 17 counted jobs."""
    if not a.baseline_root or not a.manifest_sha256: refuse("an L0 request needs --baseline-root and --manifest-sha256 (8.1 (d))")
    bm = os.path.join(ROOT, a.baseline_root, "manifest.tsv")
    if not os.path.isfile(bm): refuse("the baseline root has no manifest.tsv (8.1 (d), S16)")
    man_sha = sha256_file(bm)
    if man_sha != a.manifest_sha256: refuse("the sha256 of the baseline manifest.tsv differs from --manifest-sha256")
    rows = l0_rows()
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
        rq = f"k317-l0-{jb}"; scripts = []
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
    return reqs, dict(l0_cells_sha256=sha256_file(os.path.join(HERE, "l0-cells.tsv")), l0_provisional=L0_PROVISIONAL, map_sha256_by_job={jb: maps[jb][1] for jb in maps}, stop_rule=f"cancel a request whose run exceeds 1.5 x its projected minutes, or any request still running once the cumulative L0 core-h reaches {L0_CEILING_CORE_H:g}; {L0_STOP_NOTE}", baseline_manifest_sha256=man_sha, l0_ceiling_decision=L0_CEILING_DECISION, projection_core_h=round(core_h, 1), open_cells=[r["l0_id"] for r in unres])

def build_counted(a, work):
    prefix = "k317"
    by_req = collections.OrderedDict()
    for j in JOBS: by_req.setdefault(j[0], []).append(j)
    if len(by_req) != 17: refuse(f"the 0.9.2 plan has 17 jobs, got {len(by_req)}")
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
    global ROOT
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--package-commit", default="<FREEZE-COMMIT>"); ap.add_argument("--l0", action="store_true")
    ap.add_argument("--workflow-blob", default="d7d75265"); ap.add_argument("--root", default=".")
    ap.add_argument("--workflow-file", default="", help="the executed run-tests.yml; its git blob must start with --workflow-blob")
    ap.add_argument("--l0-map-dir", default="", help="folder of l0-map-<job>.tsv and l0-maps.sha256 (default: the harness folder)"); ap.add_argument("--baseline-root", default=""); ap.add_argument("--manifest-sha256", default="")
    ap.add_argument("--accept-over-ceiling", action="store_true", help="only after the recorded decision of 8.1 (b)")
    ap.add_argument("--inject", default="", help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    ROOT = os.path.abspath(a.root)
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
                   "job_timeout_sum_minutes": d["_job_minutes"], "plan_checks": [PLAN_CHECK_HARNESS + " requests|plan", PLAN_CHECK_SCORER + " (in the job, --files semantics; score-job.R refuses on its rows)"],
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
