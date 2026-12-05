#!/usr/bin/env python3
"""KIT-313 section 5.2: shard plan and setting-request drafts from the pilot's measured cost (pilot-cost.tsv).
Usage: make-setting-requests.py <set|acc> <outdir> <package commit, 40 hex: the AN2 commit or later>   (writes plan.tsv and one request JSON per shard; sends nothing)
Seeds: setting 1..1000 (single-cell strata G4, G6, C1, C7: 1..S); acceptance 1001..1500 (single-cell: S+1..S+A); held-out 1..500.
S and A per pilot (exact 95 percent lower bound of the modal-k share): two-sided bound (VAL-617): S4 G4 2500/1203, every other single-cell stratum 1500/662."""
import csv, json, math, sys, collections, os
mode, outdir, FREEZE = sys.argv[1], sys.argv[2], sys.argv[3]
EXTRA = sys.argv[4] if len(sys.argv) > 4 else ""   # appended to requested_by (acceptance: the limits and selection hashes)
assert len(FREEZE) == 40 and FREEZE != "ecdb3c8dcc5815f3b7001e512d6d23d93c624a16", "the pilot freeze carries the old S4; use the AN2 commit or later"
TARGET = 13000.0   # core-seconds of script work per shard (about 54 minutes on 4 workers; the pilot's job overhead is about 10 minutes)
SETTING = ["C0","C1","C2","C3","C4","C5","C7","S1","S2","S3","S4","S8","S11","S12","S13","H65","G4","G6","G4-H65","G6-H65"]
HELD = ["S5","S6","S7","S9","S10","S14"]
SINGLE = ["G4","G6","C1","C7"]
SA = {("s4","G4"): (2500, 1203)}
def sa(sim, c): return SA.get((sim, c), (1500, 662))
FILES = {"s1":"s1_classic.R","s2":"s2_limpa.R","s3":"s3_trx.R","s4":"s4_lipid_metab.R"}
cost = collections.defaultdict(dict)
for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pilot-cost.tsv")), delimiter="\t"):
    cost[r["sim"]][r["cell"]] = float(r["core_seconds_per_cell_seed"])
os.makedirs(outdir, exist_ok=True)
plan = []
def blocks(first, last, per):
    total = last - first + 1; n = max(1, math.ceil(total / per)); size = math.ceil(total / n)
    return [(first + i * size, min(size, last - (first + i * size) + 1)) for i in range(n) if first + i * size <= last]
for sim in ["s1", "s2", "s3", "s4"]:
    have = cost[sim]
    groups = []
    if mode == "set":
        groups.append(([c for c in SETTING if c in have and c not in SINGLE], 1, 1000))
        for c in SINGLE:
            if c in have: groups.append(([c], 1, sa(sim, c)[0]))
    else:
        groups.append(([c for c in SETTING if c in have and c not in SINGLE], 1001, 1500))
        groups.append(([c for c in HELD if c in have], 1, 500))
        for c in SINGLE:
            if c in have: groups.append(([c], sa(sim, c)[0] + 1, sa(sim, c)[0] + sa(sim, c)[1]))
    # the four single-cell strata share one request group when their S and A coincide
    merged = []
    for cells, a, b in groups:
        for m in merged:
            if (m[1], m[2]) == (a, b) and cells[0] in SINGLE and m[0][0] in SINGLE: m[0].extend(cells); break
        else: merged.append([list(cells), a, b])
    k = 0
    for cells, a, b in merged:
        per = TARGET / sum(have[c] for c in cells)
        for first, n in blocks(a, b, per):
            k += 1; tag = "%s-%s-%03d" % ("set" if mode == "set" else "acc", sim, k)
            args = ["k313-%s" % tag, str(n), str(n), "4", ",".join(cells)] + ([] if sim == "s2" else [str(first)])
            env = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "K124_ARMS": "1,2,7,23,31,32,33,34,41,42,43"}
            if sim == "s2": env["K124_FIRST_RUN"] = str(first)
            name = "k313-%s-%s" % (tag, FREEZE[:8])
            req = {"requested_by": "KIT-313 5.2 %s shard %s: cells %s runs %d-%d; commit %s (S1-S3 as the freeze, S4 sha256 76f22f2e), R tree head A 7815b1edc; ceiling VAL-618 (740 core-h)" % (
                       "setting" if mode == "set" else "acceptance", tag, ",".join(cells), first, first + n - 1, FREEZE[:8]),
                   "label": "KIT-313 %s %s head A commit %s" % (mode, tag, FREEZE[:8]), "package_commit": FREEZE, "base_commit": "none", "tools_ref": FREEZE,
                   "tests": [], "shards": 1, "file_timeout_minutes": 45, "file_timeouts": {},
                   "extra_packages": ["sva","ruv","RUVSeq","EDASeq","limpa","digest"], "env": {}, "check": False,
                   "scripts": [{"path": "docs/qa/workflow-execution/kit/kit-313/sim/" + FILES[sim], "args": args, "env": env,
                                "out": "k313-%s" % tag, "out_pattern": "\\.(tsv|log|txt)$", "timeout_minutes": 120}],
                   "fetch_refs": ["sim-k124-exact"], "blas": "reference", "os": "ubuntu-22.04"}
            req["requested_by"] = (req["requested_by"] + EXTRA)[:300]
            json.dump(req, open(os.path.join(outdir, name + ".json"), "w"), indent=2)
            plan.append((name, sim, ",".join(cells), first, n, round(n * sum(have[c] for c in cells) / 3600, 3)))
w = csv.writer(open(os.path.join(outdir, "plan.tsv"), "w"), delimiter="\t"); w.writerow(["request", "sim", "cells", "first_run", "runs", "script_core_hours"]); w.writerows(plan)
per = collections.defaultdict(lambda: [0, 0.0])
for p in plan: per[p[1]][0] += 1; per[p[1]][1] += p[5]
print({s: (v[0], round(v[1], 1)) for s, v in per.items()}, "shards", len(plan), "script core-h", round(sum(p[5] for p in plan), 1))
