#!/usr/bin/env python3
"""KIT-295 run 3: builds the report-step request (a run-tests request, `scripts` only) from the committed outputs of the counted requests.
Usage (package root): python3 -I make-report-request.py --inputs <folder> --package-commit <40 hex> --out <request.json> [--prefix k295r3]
<folder> holds one folder per counted request: <folder>/<request>/scripts/<n>/out. In a request the LAST script folder holding plan-columns.tsv is the score job's;
every other script folder holding a unit folder with cells.tsv is a counted script's. Per request the report step runs, into one results folder
`k295r3-results-<request>` (next to table-twin.tsv): k317-report-filter.R (the score job's folder), k317-refused-cells.R (R2: refused-cells.tsv, every counted
script's folder; the replica runs of the score job are excluded) and k317-collate-checks.R (checks.tsv, every counted script's folder). The replica check runs first
when the two R6b jobs are present, and its table is the filter's fourth argument for a job-b request (the 0.9.2 order). Nothing is run here; the request is not sent."""
import argparse, json, os, re, sys

H = "docs/qa/workflow-execution/kit/kit-317/harness"

def refuse(msg):
    sys.stderr.write("REFUSED: " + msg + "\n"); sys.exit(1)

def script_dirs(req_dir):
    s = os.path.join(req_dir, "scripts")
    if not os.path.isdir(s): refuse(f"no scripts folder in {req_dir}")
    return sorted((d for d in os.listdir(s) if d.isdigit()), key=int)

def has_cells(out):
    return os.path.isdir(out) and any(os.path.isfile(os.path.join(out, u, "cells.tsv")) for u in os.listdir(out) if os.path.isdir(os.path.join(out, u)))

def step(path, args, out):
    return {"path": f"{H}/{path}", "args": args, "env": {}, "out": out, "out_pattern": r"\.(tsv|txt)$", "timeout_minutes": 10}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True); ap.add_argument("--package-commit", required=True); ap.add_argument("--out", required=True); ap.add_argument("--prefix", default="k295r3")
    a = ap.parse_args()
    if not re.fullmatch(r"[0-9a-f]{40}", a.package_commit): refuse("--package-commit must be a 40-hex commit")
    reqs = sorted(d for d in os.listdir(a.inputs) if d.startswith(a.prefix) and os.path.isdir(os.path.join(a.inputs, d)))
    if not reqs: refuse("no request folder in --inputs")
    rel = lambda *p: os.path.join(os.path.relpath(a.inputs), *p).replace(os.sep, "/")
    scripts = []
    ha = next((r for r in reqs if r.endswith("metab-h-a")), None); hb = next((r for r in reqs if r.endswith("metab-h-b")), None)
    if ha and hb:
        scripts.append(step("k317-replica-check.R", [rel(ha, "scripts/1/out"), rel(hb, "scripts/1/out"), "k295r3-replica-check"], "k295r3-replica-check"))
    for r in reqs:
        dirs = script_dirs(os.path.join(a.inputs, r))
        scored = [d for d in dirs if os.path.isfile(os.path.join(a.inputs, r, "scripts", d, "out", "plan-columns.tsv"))]
        if not scored: refuse(f"{r}: no score job folder (plan-columns.tsv)")
        sc = scored[-1]
        counted = [d for d in dirs if d != sc and has_cells(os.path.join(a.inputs, r, "scripts", d, "out"))]
        if not counted: refuse(f"{r}: no counted script folder (a unit folder with cells.tsv)")
        res = f"{a.prefix}-results-{r}"
        sout = rel(r, "scripts", sc, "out")
        fargs = [sout, sout + "/plan-columns.tsv", res] + (["k295r3-replica-check/replica-check.tsv"] if r == hb else [])
        scripts.append(step("k317-report-filter.R", fargs, res))
        cout = [rel(r, "scripts", d, "out") for d in counted]
        scripts.append(step("k317-refused-cells.R", [res + "/refused-cells.tsv"] + cout + ["--exclude", sout + "/replica-runs.txt"], res))
        scripts.append(step("k317-collate-checks.R", [res + "/checks.tsv"] + cout, res))
    d = {"requested_by": "KIT-295 third run report step: report filter, refused cells (R2) and checks collation per request; inputs committed on the run branch; not sent until the coordinator's word",
         "label": f"KIT-295 run 3 report step on {len(reqs)} requests (pinned scripts)", "package_commit": a.package_commit, "base_commit": "none", "tools_ref": "", "tests": [], "shards": 1,
         "file_timeout_minutes": 45, "file_timeouts": {}, "extra_packages": [], "env": {}, "check": False, "scripts": scripts, "fetch_refs": [], "blas": "reference", "os": "ubuntu-22.04"}
    with open(a.out, "w") as fh: json.dump(d, fh, indent=2)
    print(f"report request: {len(reqs)} requests, {len(scripts)} scripts")

main()
