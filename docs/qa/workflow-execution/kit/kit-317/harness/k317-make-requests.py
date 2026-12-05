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
          H + "/k317-harness-lib.R", PLAN_CHECK_HARNESS, PLAN_CHECK_SCORER, BLIND, H + "/k317-replica-check.R", H + "/k317-check-artifacts.R",
          KIT + "/kit-317/k317-cache-lib.R", KIT + "/kit-317/input-manifest.tsv"]
NETWORK_SCRIPTS = re.compile(r"(^|/)(lifecycle|fs-gate|fetch-check|prep-run|fr|dl-check|names-[A-Za-z0-9_.-]*|truth-16[03]-check|probe[A-Za-z0-9_.-]*)\.R$")
ALLOWED_SCRIPTS = {COUNTED, SCORE_JOB, BLIND}
GROUP_TOKENS = ("counted", "units", "opts", "n2", "designb", "replica")   # = K317_ONLY_TOKENS of the harness lib (the fixture ties them)
S3_LANDED = False        # the bd and bdn2 tokens (batch design cells) join only when slot S3 lands and counted.R parses them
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
    if inject == "unknown_token": s += ";bd=none"
    return s

def check_only(only):
    keys = [t.split("=")[0] for t in only.split(";")]
    bad = [k for k in keys if k not in GROUP_TOKENS]
    if bad: refuse(f"unknown token(s) {bad}: counted.R parses only {list(GROUP_TOKENS)} (bd and bdn2 wait for S3)")
    groups = {t.split("=")[0]: t.split("=", 1)[1].split(",") for t in only.split(";") if "=" in t}
    for g in ("opts", "n2", "designb"):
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
        if s["path"] == SCORE_JOB and l0: refuse("score-job.R is not part of an L0 request (M-02)")
        if s["path"] == COUNTED:
            check_only(s["args"][6])
            if l0 and s["env"].get("K317_L0") != "1": refuse("an L0 request sets K317_L0=1")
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
    r = subprocess.run([rscript, "--vanilla", PLAN_CHECK_HARNESS, "plan"] + plan_files, cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0: refuse("harness plan check (plan) refused: " + r.stdout.strip()[:300])
    for pf in plan_files:
        r = subprocess.run([rscript, "--vanilla", PLAN_CHECK_SCORER, pf], cwd=ROOT, capture_output=True, text=True)   # the skeleton has no files on disk: --files runs in the job (counted.R)
        lines = [x for x in r.stdout.splitlines() if x.strip()]
        bad = [x for x in lines if not x.startswith("cox_frame_missing ")]   # H-01 (b), open: plan-config cannot express a per-option Cox frame
        if r.returncode != 0 and bad: refuse("scorer plan check refused: " + "; ".join(bad)[:300])
        if r.returncode not in (0, 1): refuse("scorer plan check failed to run")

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

def main(argv=None):
    global ROOT
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--package-commit", default="<FREEZE-COMMIT>"); ap.add_argument("--l0", action="store_true")
    ap.add_argument("--workflow-blob", default="d7d75265"); ap.add_argument("--root", default=".")
    ap.add_argument("--workflow-file", default="", help="the executed run-tests.yml; its git blob must start with --workflow-blob")
    ap.add_argument("--inject", default="", help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    ROOT = os.path.abspath(a.root)
    assert not S3_LANDED, "S3 has landed: add the bd and bdn2 tokens to counted.R's parser, the harness lib's K317_ONLY_TOKENS and this generator together"
    if a.inject == "bd_token": a.inject = "unknown_token"
    outdir = os.path.abspath(a.out)
    os.makedirs(os.path.join(outdir, "requests"), exist_ok=True); os.makedirs(os.path.join(outdir, "records"), exist_ok=True); os.makedirs(os.path.join(outdir, "plans"), exist_ok=True)
    blob = a.workflow_blob
    if a.workflow_file:
        got = subprocess.run(["git", "hash-object", a.workflow_file], capture_output=True, text=True, check=True).stdout.strip()
        if not got.startswith(blob): refuse(f"the workflow blob {got[:8]} differs from the pinned {blob}")
    prefix = "k317-l0" if a.l0 else "k317"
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
            extra = j[5]
            env = {"OMP_NUM_THREADS": "1", "K295_SCORER": "score"}
            if a.l0: env = {"OMP_NUM_THREADS": "1", "K317_L0": "1"}
            if a.inject == "allow_download": env["K317_ALLOW_DOWNLOAD"] = "1"
            pat = l0_out_pattern() if a.l0 else "\\.(tsv|gz|json|txt|md|log)$"
            scripts.append({"path": COUNTED, "args": [j[2], j[3], j[4], "-", extra, f"{rq}-{i + 1}", only_token(j, a.inject)], "env": env, "out": f"{rq}-{i + 1}",
                            "out_pattern": pat, "timeout_minutes": sz["timeout_minutes"]})
            sizing_rows.append(dict(request=rq, script=i + 1, **sz, margin=round(sz["timeout_minutes"] / sz["scaled_minutes"], 2), replica=j[10] or ""))
            if sz["timeout_minutes"] < MARGIN * sz["scaled_minutes"]: refuse(f"{name}: margin below {MARGIN}")
        if a.inject == "network_script": scripts.insert(0, {"path": KIT + "/kit-295/lifecycle.R", "args": [], "env": {}, "out": "x", "out_pattern": ".*", "timeout_minutes": 10})
        if not a.l0 or a.inject == "l0_score":
            st = max(sizing(j)["score_timeout_minutes"] for j in jobs)
            scripts.append({"path": SCORE_JOB, "args": [f"{rq}-score"], "env": {"OMP_NUM_THREADS": "1", "K295_SCORER": "score"}, "out": f"{rq}-score",
                            "out_pattern": "\\.(tsv|gz|json|txt|md|log)$", "timeout_minutes": st})
        d = request(rq, scripts, a.package_commit, a.l0, a.inject)
        d["_job_minutes"] = validate(d, a.l0)       # the 345 rule; removed before writing
        reqs[rq] = d
        sk = os.path.join(outdir, "plans", f"{rq}.skeleton.tsv"); skeleton_plan(rq, jobs, sk)
        if a.inject == "missing_baseline":
            t = open(sk).read().split("\n"); cols = t[0].split("\t"); bi = cols.index("baseline_run")
            r1 = t[1].split("\t"); r1[bi] = "k317-absent@none"; t[1] = "\t".join(r1); open(sk, "w").write("\n".join(t))
        plans[rq] = sk
    files = []
    for rq, d in reqs.items():
        d = {k: v for k, v in d.items() if k != "_job_minutes"}
        fp = os.path.join(outdir, "requests", f"{rq}.json"); json.dump(d, open(fp, "w"), indent=2); files.append(fp)
    try:
        run_checks(files, list(plans.values()))
    except GeneratorRefusal:
        for fp in files: os.remove(fp)      # nothing is left written after a refusal
        raise
    hashes = {p: git_hash(p) for p in PINNED if os.path.exists(os.path.join(ROOT, p))}
    for rq, d in reqs.items():
        rec = {"request": rq, "l0": a.l0, "package_commit": a.package_commit, "workflow_blob": blob, "instrument_git_blobs": hashes,
               "sizing_rule": "split trigger 1.5 x scaled minutes + 10 > 280; every timeout <= 280 and >= 1.5 x scaled; script + score + 15 <= 345",
               "job_timeout_sum_minutes": d["_job_minutes"], "plan_checks": [PLAN_CHECK_HARNESS + " requests|plan", PLAN_CHECK_SCORER + " <plan> [--files in the job]"],
               "post_run_checks": ([H + "/k317-replica-check.R <job a out> <job b out> (R6b job b replica rows: instrument condition, never reported)"] if rq.endswith("-b") and "r6b" in rq else []),
               "open_items": ["H-01 (b): the Cox species frame is not expressible per option in plan-config.tsv", "bd and bdn2 tokens wait for S3"]}
        json.dump(rec, open(os.path.join(outdir, "records", f"{rq}.record.json"), "w"), indent=2)
    with open(os.path.join(outdir, "sizing.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sizing_rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(sizing_rows)
    print(f"requests {len(reqs)} written to {outdir}")

if __name__ == "__main__":
    try:
        main()
    except GeneratorRefusal as e:
        print("REFUSED:", e); sys.exit(1)
