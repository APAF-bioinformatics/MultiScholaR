# KIT-303 stage 2 counted run: the request files and the plan (stdlib). Usage: python3 -I make-counted-requests.py <package_commit>
import json, os, sys
D = "docs/qa/workflow-execution/kit/kit-303"
head = sys.argv[1]
pat = r"\.(tsv|gz|json|txt)$"
base = {"base_commit": "none", "tools_ref": "", "tests": [], "shards": 1, "file_timeout_minutes": 45, "file_timeouts": {},
        "extra_packages": ["sva"], "env": {}, "check": False, "fetch_refs": [], "blas": "reference", "os": "ubuntu-22.04"}
def split(n, parts, first=1):
    q, r = divmod(n, parts); out = []; a = first
    for i in range(parts):
        b = a + q + (1 if i < r else 0) - 1; out.append((a, b)); a = b + 1
    return out
# (label, cells, replicate ranges, planned script minutes per chunk (check-mode upper bound x 0.8, four workers))
plan = []
plan += [("P0", "P0", split(200, 3), 28), ("P1", "P1", split(200, 4), 28), ("P2", "P2", split(200, 3), 24), ("P3", "P3", split(100, 3), 32),
         ("L2M2", "L2,M2", split(1000, 6), 29), ("L1M1", "L1,M1", split(400, 3), 26), ("P5", "P5", split(100, 3), 28)]
reqs = {}
rows = []
n = 0
for label, cells, ranges, minutes in plan:
    for a, b in ranges:
        n += 1
        name = "k303-c%02d" % n
        job = "c%02d" % n
        r = {"requested_by": "KIT-303 stage 2 counted run, %s replicates %d to %d (declaration: predictions.md, predictions-stage2.md; bound to staging 772ef79b8, this head is code-identical)" % (cells, a, b),
             "label": "KIT-303 counted %s %d-%d %s" % (cells, a, b, head[:8]), "package_commit": head, **base,
             "scripts": [{"path": D + "/sim-k303.R", "args": ["A", cells, str(a), str(b), "k303-" + job],
                          "env": {"OMP_NUM_THREADS": "1", "K303_JOB": job, "K303_L8_CELLS": "none"},
                          "out": "k303-" + job, "out_pattern": pat, "timeout_minutes": 90}]}
        reqs[name] = r; rows.append((name, cells, a, b, minutes))
# limpa: 230 runs per cell; two requests
for k, cells in enumerate(["C0,C2,C4", "C1,C7,S1,S4"], 1):
    n += 1
    name = "k303-c%02d" % n
    job = "limpa%d" % k
    reqs[name] = {"requested_by": "KIT-303 stage 2 counted limpa run, cells %s, 230 runs each (re-cost gate passed at the lifecycle: 5.9 core-hours < 10.0)" % cells,
                  "label": "KIT-303 counted limpa %s %s" % (cells, head[:8]), "package_commit": head, **base,
                  "scripts": [{"path": D + "/sim-k303-limpa.R", "args": ["k303-" + job, "230", "230", "4", cells],
                               "env": {"OMP_NUM_THREADS": "1", "K303_JOB": job}, "out": "k303-" + job, "out_pattern": pat, "timeout_minutes": 90}]}
    rows.append((name, "limpa " + cells, 1, 230, 25 if k == 1 else 33))
# the repaired L-2 and L-3b checks as one small lifecycle request (VAL-54, send 1 of 3 for these two instrument defects)
reqs["k303-l1-repair"] = {"requested_by": "KIT-303 lifecycle repair send: L-2 and L-3b instrument defects (VAL-54, 1 of 3); checks only, P2 and P0 seeds 1 to 2",
    "label": "KIT-303 lifecycle repair L-2 L-3b " + head[:8], "package_commit": head, **base,
    "scripts": [{"path": D + "/sim-k303.R", "args": ["A", "P2,P0", "1", "2", "k303-l1-repair"],
                 "env": {"OMP_NUM_THREADS": "1", "K303_CHECKS": "1", "K303_JOB": "l1-repair", "K303_L8_CELLS": "none"},
                 "out": "k303-l1-repair", "out_pattern": pat, "timeout_minutes": 60}]}
os.makedirs(D + "/requests", exist_ok=True)
keys = ["requested_by", "label", "package_commit", "base_commit", "tools_ref", "tests", "shards", "file_timeout_minutes", "file_timeouts",
        "extra_packages", "env", "check", "scripts", "fetch_refs", "blas", "os"]
for name, r in reqs.items():
    with open("%s/requests/%s.json" % (D, name), "w") as f:
        json.dump({k: r[k] for k in keys}, f, indent=2); f.write("\n")
with open(D + "/counted-plan.tsv", "w") as f:
    f.write("request\tcells\tfirst\tlast\tplanned_script_minutes\n")
    for row in rows: f.write("\t".join(str(x) for x in row) + "\n")
print(len(reqs), "requests")
