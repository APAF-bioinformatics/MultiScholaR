#!/usr/bin/env python3
"""KIT-316 pilot reading and projection of the counted simulator runs (seconds and megabytes only; no R, no package).
usage: python3 -I k316_projection.py <downloads root> <out dir>
<downloads root> holds one directory per run, as `gh run download <id> -D <root>/run-pilot-<s>-<shard>-<n>` leaves it (the
pilot requests kit316-s-pilot-<s>-<shard>-<n>) and `<root>/run-lc-<s>-<n>` for the lifecycles (BN and BA carry no pilot:
their seconds are the lifecycle's). Reads scripts/scripts.tsv and scripts/1/out/<s>-runs.tsv with the script's table of
seconds per run (classic: the meta file). Writes <out dir>/pilot-seconds.tsv (per script and cell: runs, crashed and
refused rows, seconds per run in total and per arm, per request of the new arms, peak megabytes), projection.tsv and
cuts.tsv (committed as pilot/projection-cuts.tsv), and prints them.
The projection (ticket 6.2, pilot projection gate): per cell, runs of 5.3 x (measured seconds per run + the arms the pilot
head could not run, extrapolated: arm 31 as arm 8 and arm 64 as arm 62 on H65; arm 51 as arm 1, arms 52 and 17 as arm 7
and arm 65 as twice arm 62 on the six declared-batch cells; D6 as 10 % of the after requests; the three medians of the
reference arms as one arm 1), times the measured occupancy of the four cores (script seconds x 4 / sum of run seconds),
plus the set-up of one job per K316_JOB_CORE_H core-h of work (default 16: four-hour jobs, the coordinator's decision of
2026-12-05; 8 gives the first projection of 313.9; K316_JOB_SETUP core-h each, default 0.75, the pilot's measured mean of
plan, set-up and results). A BP50 run whose relabelling leaves one batch level is a counted run with a classed outcome
("not applicable"): it costs no more than a measured BP50 run and changes no line here (expected 300 x 2 / 924 = 0.65 runs
per script that runs BP50)."""
import csv, glob, os, re, statistics, sys, math

root, out_dir = sys.argv[1:3]
os.makedirs(out_dir, exist_ok=True)
NAMES = {"s1": "classic", "s2": "limpa", "s3": "transcriptomics", "s4": "lipid/metab"}
FULL = ["C3", "CR", "S13", "C0", "S14", "T025", "T05", "T1", "C1", "S1", "S4", "S7", "C5", "S3", "S11", "R6N12", "C4", "C7", "G4",
        "G6", "H65", "S8", "BP25", "BP50", "BU", "BC", "BM"]
DECLARED = ["S8", "BP25", "BP50", "BU", "BC", "BM"]
CELLS = {"s1": FULL, "s3": FULL, "s4": [c for c in FULL if c not in ("BP25", "BP50", "BU", "BC", "BM")],
         "s2": ["C0", "C3", "CR", "C5", "T05", "R6N12", "S8", "BU", "H65"]}
RUNS = lambda cell: 500 if cell in ("C3", "CR", "S13", "C0") else 300
RULE_RUNS = 20          # BN and BA
ARMS = ["1", "2", "7", "8", "61", "62", "63"]


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def number(text):
    try:
        value = float(text)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def mean(values):
    values = [v for v in values if v is not None]
    return statistics.mean(values) if values else None


pilot_rows = []          # the per-cell table
shards = []              # per shard: script, name, script seconds, sum of run seconds
per_cell = {}            # (script, cell) -> dict
for s in ("s1", "s2", "s3", "s4"):
    for d in sorted(glob.glob(os.path.join(root, "run-pilot-%s-*" % s))):
        scripts = table(os.path.join(d, "scripts", "scripts.tsv"))
        out = os.path.join(d, "scripts", "1", "out")
        runs_path = os.path.join(out, "%s-runs.tsv" % s)
        if not os.path.exists(runs_path):
            print("NO RUNS TABLE", d, scripts)
            continue
        rows = table(runs_path)
        totals = {}      # (cell, run) -> total seconds; or cell -> mean (classic)
        cell_mean_total = {}
        if s == "s1":
            for line in open(os.path.join(out, "s1-runs.meta.txt")):
                hit = re.search(r"cell (\S+): (\d+) runs, wall (\d+) s, mean seconds per run ([0-9.]+)", line)
                if hit:
                    cell_mean_total[hit.group(1)] = float(hit.group(4))
        else:
            name, column = {"s2": ("s2-data.tsv", "total_seconds"), "s3": ("s3-timing.tsv", "total_seconds"), "s4": ("s4-timing.tsv", "seconds_total")}[s]
            for r in table(os.path.join(out, name)):
                totals[(r["cell"], r["run"])] = number(r[column])
        cells = []
        for r in rows:
            if r["cell"] not in cells:
                cells.append(r["cell"])
        shard_sum = 0.0
        for cell in cells:
            mine = [r for r in rows if r["cell"] == cell]
            runs = sorted(set(r["run"] for r in mine))
            arm_seconds = {}
            for arm in sorted(set(r["arm"] for r in mine), key=lambda a: int(a)):
                per_run = {}
                for r in mine:
                    if r["arm"] == arm and number(r["seconds"]) is not None:
                        per_run.setdefault(r["run"], number(r["seconds"]))        # one value per run (a subset row repeats it)
                arm_seconds[arm] = mean(list(per_run.values()))
            total = cell_mean_total.get(cell) if s == "s1" else mean([totals.get((cell, run)) for run in runs])
            requests = {}
            for r in mine:
                if r["arm"] in ("61", "62", "63") and r.get("dg_time") not in (None, "", "NA"):
                    for pair in r["dg_time"].split(";"):
                        key, value = pair.split("=")
                        requests.setdefault(r["arm"] + ":" + key, []).append(float(value))
            memory = [number(r.get("dg_mem")) for r in mine if r["arm"] in ("61", "62", "63")]
            memory = [m for m in memory if m is not None]
            entry = {"script": s, "cell": cell, "runs": len(runs), "crashed": sum(r["status"] == "crashed" for r in mine),
                     "refused": sum(r["status"] == "refused" for r in mine), "total": total, "arms": arm_seconds,
                     "requests": {k: statistics.mean(v) for k, v in requests.items()}, "peak_mb": max(memory) if memory else None,
                     "arms_run": sorted(arm_seconds, key=int), "shard": os.path.basename(d)}
            per_cell[(s, cell)] = entry
            if total is not None:
                shard_sum += total * len(runs)
        shards.append({"script": s, "shard": os.path.basename(d), "exit": scripts[0]["exit"], "seconds": float(scripts[0]["seconds"]),
                       "run_seconds": shard_sum, "cells": ",".join(cells)})

fmt = lambda v, digits=2: "" if v is None else ("%." + str(digits) + "f") % v
with open(os.path.join(out_dir, "pilot-seconds.tsv"), "w") as handle:
    all_arms = sorted({a for e in per_cell.values() for a in e["arms"]}, key=int)
    handle.write("\t".join(["script", "cell", "runs", "crashed_rows", "refused_rows", "seconds_per_run_total"] + ["arm_%s" % a for a in all_arms] +
                           ["before_shuffle", "decoy_before_shuffle", "after_cheap_62", "after_cheap_63", "after_d8_63", "peak_mb_new_arms"]) + "\n")
    for (s, cell), e in per_cell.items():
        q = e["requests"]
        handle.write("\t".join([NAMES[s], cell, str(e["runs"]), str(e["crashed"]), str(e["refused"]), fmt(e["total"])] +
                               [fmt(e["arms"].get(a), 3) for a in all_arms] +
                               [fmt(q.get("61:before.shuffle")), fmt(q.get("61:decoy.before.shuffle")), fmt(q.get("62:after.cheap")),
                                fmt(q.get("63:after.cheap")), fmt(q.get("63:after.d8")), fmt(e["peak_mb"], 0)]) + "\n")
print(open(os.path.join(out_dir, "pilot-seconds.tsv")).read())
print("shards: script, shard, exit, script seconds, sum of run seconds, occupancy (script seconds x 4 / run seconds)")
occupancy = {}
for sh in shards:
    ratio = sh["seconds"] * 4 / sh["run_seconds"] if sh["run_seconds"] else None
    occupancy.setdefault(sh["script"], []).append((sh["seconds"] * 4, sh["run_seconds"]))
    print("  %s %s exit %s %7.0f s %8.0f s %s  %s" % (sh["script"], sh["shard"], sh["exit"], sh["seconds"], sh["run_seconds"], fmt(ratio), sh["cells"]))

# ---- projection -------------------------------------------------------------------------------------------------------------
# Rule cells BN and BA: the lifecycle's seconds (arm 1 and arm 61), 20 runs each.
def lifecycle_rule_seconds(s):
    best = None
    for d in sorted(glob.glob(os.path.join(root, "run-lc-%s-*" % s))):
        path = os.path.join(d, "scripts", "1", "out", "lifecycle-%s-rows.tsv" % s)
        if not os.path.exists(path):
            continue
        rows = table(path)
        value = 0.0
        for cell in ("BN", "BA"):
            for arm in ("1", "61"):
                seconds = [number(r["seconds"]) for r in rows if r["cell"] == cell and r["arm"] == arm and r["status"] == "ok"]
                value += (mean(seconds) or 0.0)
        if value > 0:
            best = value          # the later lifecycle wins (sorted)
    return best


JOB_SETUP_CORE_H = float(os.environ.get("K316_JOB_SETUP", "0.75"))       # plan + set-up of the scripts job + results, per request
JOB_COMPUTE_CORE_H = float(os.environ.get("K316_JOB_CORE_H", "16"))       # 16 = four hours of a 4-core job per counted request (coordinator, 2026-12-05)
cost = {}
factors = {}
lines = []
grand = {"base": 0.0, "new": 0.0, "extra": 0.0, "idle": 0.0, "setup": 0.0}
print("\nprojection of the counted runs (core-h)")
header = ["script", "cell_seeds", "cells_missing_from_pilot", "base_arms_and_shared", "new_arms_61_62_63", "arm_61", "arm_62", "arm_63", "extrapolated_31_51_52_17_64_65_D6_medians",
          "idle_cores", "jobs", "job_setup", "total"]
lines.append("\t".join(header))
for s in ("s1", "s3", "s4", "s2"):
    base = new = extra = 0.0
    split = {"61": 0.0, "62": 0.0, "63": 0.0}
    seeds = 0
    missing = []
    for cell in CELLS[s]:
        e = per_cell.get((s, cell))
        if e is None or e["total"] is None:
            missing.append(cell)
            continue
        runs = RUNS(cell)
        seeds += runs
        arm = lambda a: e["arms"].get(a) or 0.0
        new_seconds = arm("61") + arm("62") + arm("63")
        base_seconds = e["total"] - new_seconds
        added = 0.0
        after = arm("62") + arm("63")
        if cell == "H65":
            added += arm("8") + arm("62")                     # arm 31 as arm 8; arm 64 as arm 62
            after += arm("62")
        if cell in DECLARED:
            added += arm("1") + 2 * arm("7") + 2 * arm("62")  # arm 51 as arm 1; arms 52 and 17 as arm 7; arm 65 as twice arm 62
            after += 2 * arm("62")
        added += 0.10 * after + arm("1")                      # D6 beside the after requests; the three medians per reference arm
        cost[(s, cell)] = base_seconds + new_seconds + added
        base += runs * base_seconds
        new += runs * new_seconds
        for a in split:
            split[a] += runs * arm(a)
        extra += runs * added
    rule = lifecycle_rule_seconds(s)
    if rule is not None and s != "s2":                     # limpa runs no rule cell in the counted plan (5.3)
        new += RULE_RUNS * rule
        seeds += 2 * RULE_RUNS
    pairs = occupancy.get(s, [])
    factor = sum(p[0] for p in pairs) / sum(p[1] for p in pairs) if pairs and sum(p[1] for p in pairs) else 1.0
    factor = max(factor, 1.0)
    factors[s] = factor
    compute = (base + new + extra) / 3600.0
    idle = compute * (factor - 1.0)
    jobs = max(1, math.ceil((compute + idle) / JOB_COMPUTE_CORE_H))
    setup = jobs * JOB_SETUP_CORE_H
    total = compute + idle + setup
    grand["base"] += base / 3600; grand["new"] += new / 3600; grand["extra"] += extra / 3600; grand["idle"] += idle; grand["setup"] += setup
    lines.append("\t".join([NAMES[s], str(seeds), ",".join(missing) or "none", fmt(base / 3600, 1), fmt(new / 3600, 1), fmt(split["61"] / 3600, 1), fmt(split["62"] / 3600, 1), fmt(split["63"] / 3600, 1), fmt(extra / 3600, 1),
                            "%s (x%.2f)" % (fmt(idle, 1), factor), str(jobs), fmt(setup, 1), fmt(total, 1)]))
total = sum(grand.values())
lines.append("\t".join(["all four", "", "", fmt(grand["base"], 1), fmt(grand["new"], 1), "", "", "", fmt(grand["extra"], 1), fmt(grand["idle"], 1), "", fmt(grand["setup"], 1), fmt(total, 1)]))
open(os.path.join(out_dir, "projection.tsv"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# ---- the cut order of ticket 6.2 at the measured rates ----------------------------------------------------------------------
def plan_total(runs_of):
    value = 0.0
    for (s, cell), seconds in cost.items():
        compute = runs_of(s, cell) * seconds / 3600.0 * factors.get(s, 1.0)
        value += compute * (1.0 + JOB_SETUP_CORE_H / JOB_COMPUTE_CORE_H)          # set-up in proportion
    return value


current = {key: RUNS(key[1]) for key in cost}
steps = [
    ("1 limpa drops C5, T05, BU", lambda s, c: 0 if s == "s2" and c in ("C5", "T05", "BU") else None),
    ("2 BM and S7 dropped in the three full scripts", lambda s, c: 0 if s != "s2" and c in ("BM", "S7") else None),
    ("3 the median, order and description cells from 300 to 200 runs",
     lambda s, c: 200 if c in ("S14", "T025", "T05", "T1", "C1", "S1", "S4", "S11", "C4", "C7", "G4", "G6", "BP25", "BP50", "BC") else None),
    ("4 the 80 % mark cells from 300 to 200 runs", lambda s, c: 200 if c in ("S8", "R6N12", "S3", "C5", "BU", "H65") else None),
]
print("\ncut order of 6.2 at the measured rates (core-h, set-up in proportion, BN and BA left out)")
before = plan_total(lambda s, c: current[(s, c)])
print("  no cut\t%.1f" % before)
cut_lines = ["step\tsaves\tleaves", "no cut\t\t%.1f" % before]
for name, rule in steps:
    for key in current:
        value = rule(*key)
        if value is not None and current[key] > value:
            current[key] = value
    after = plan_total(lambda s, c: current[(s, c)])
    print("  %s\tsaves %.1f\tleaves %.1f" % (name, before - after, after))
    cut_lines.append("%s\t%.1f\t%.1f" % (name, before - after, after))
    before = after
open(os.path.join(out_dir, "cuts.tsv"), "w").write("\n".join(cut_lines) + "\n")
