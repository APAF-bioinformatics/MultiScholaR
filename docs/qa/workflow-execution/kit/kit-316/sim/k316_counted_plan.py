#!/usr/bin/env python3
"""KIT-316: the counted shard plan of the four simulators (implementation audit I-03; seconds only; no R, no package).
usage: python3 -I k316_counted_plan.py <pilot dir> <out tsv>
Cells, runs, seed blocks and arms are those frozen in predictions.md S5.1; the seconds per run are those of the second
projection (k316_projection2.py, "floored": the pilot's seconds rescaled by the lifecycle of record, no ratio below 1,
times the measured occupancy of the four cores). Nothing here reads a result.

One job = one request = one invocation of a run copy on four cores:
  Rscript k316_<s>.R <out> <runs> <runs> 4 <cells> <first run>      (K124_FIRST_RUN=<first run> as well: limpa reads it)
with K124_ARMS=1,2,7,8,17,31,51,52,61,62,63,64,65 and no K316_REDACT. The run count is passed twice (the scripts take
one count for the cells named C... and one for the others; CR's count is set by neither name rule in classic and limpa,
so every job names cells of one run count). A job's cells share their seed block (first run 2,001; C1, C7, G6 3,001;
G4 4,001) and their run range; a cell whose runs do not fit one job is cut into consecutive run ranges of equal length.
A job is filled to at most FILL core-h of projected work (set-up of 0.75 core-h beside it) inside a four-hour limit
(16 core-h): the room is for a slower runner. BN and BA (20 runs, arms 1 and 61) go with a job of their script as
their own invocation would cost a set-up: they are one further job per script, projected below 1 core-h.
The first counted send is job 1 of transcriptomics; it is compared with its projection before the rest go (VAL-637 (5)).
A correction block (S5.1) is not planned here: it is used only by a recorded correction."""
import csv, math, os, re, sys

pilot_dir, out_path = sys.argv[1:3]
NAMES = {"s1": "classic", "s2": "limpa", "s3": "transcriptomics", "s4": "lipid/metab"}
FULL = ["C3", "CR", "S13", "C0", "S14", "T025", "T05", "T1", "C1", "S1", "S4", "S7", "C5", "S3", "S11", "R6N12", "C4", "C7", "G4",
        "G6", "H65", "S8", "BP25", "BP50", "BU", "BC", "BM"]
DECLARED = ["S8", "BP25", "BP50", "BU", "BC", "BM"]
CELLS = {"s1": FULL, "s3": FULL, "s4": FULL, "s2": ["C0", "C3", "CR", "C5", "T05", "R6N12", "S8", "BU", "H65"]}
FIRST = {"C1": 3001, "C7": 3001, "G6": 3001, "G4": 4001}
PILOT_ARMS = ["1", "2", "7", "8", "61", "62", "63"]
ARMS = "1,2,7,8,17,31,51,52,61,62,63,64,65"
SETUP, LIMIT, FILL = 0.75, 16.0, 12.0
PATTERN = {"s1": "^s1-runs\\.(tsv|meta\\.txt|log)$", "s2": "^s2-(runs\\.tsv|runs\\.meta\\.txt|data\\.tsv|errors\\.tsv)$",
           "s3": "^s3-(runs\\.tsv|runs\\.meta\\.txt|timing\\.tsv|events\\.tsv)$", "s4": "^s4-(runs\\.tsv|runs\\.meta\\.txt|timing\\.tsv|notes\\.tsv)$"}


def runs_of(cell):
    return 500 if cell in ("C3", "CR", "S13", "C0") else 300


def arms_of(cell):
    if cell in DECLARED:
        return ["1", "2", "7", "61", "62"], ["17", "51", "52", "65"]
    if cell == "H65":
        return PILOT_ARMS, ["31", "64"]
    return PILOT_ARMS, []


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return 0.0


by_name = {v: k for k, v in NAMES.items()}
pilot = {}
for r in table(os.path.join(pilot_dir, "pilot-seconds.tsv")):
    arms = {a: number(r.get("arm_" + a)) for a in PILOT_ARMS}
    pilot[(by_name[r["script"]], r["cell"])] = {"arms": arms, "outside": max(number(r["seconds_per_run_total"]) - sum(arms.values()), 0.0)}
life = {(r["script"], r["cell"], r["arm"]): number(r["seconds"]) for r in table(os.path.join(pilot_dir, "lifecycle-seconds.tsv"))}
occupancy = {}
for r in table(os.path.join(pilot_dir, "projection.tsv")):
    hit = re.search(r"\(x([0-9.]+)\)", r.get("idle_cores") or "")
    if hit and r["script"] in by_name:
        occupancy[by_name[r["script"]]] = float(hit.group(1))

rows, total = [], 0.0
for s in ("s3", "s1", "s4", "s2"):
    ratio = {}
    for a in PILOT_ARMS:
        cells = [c for c in CELLS[s] if (s, c, a) in life and pilot.get((s, c), {}).get("arms", {}).get(a, 0.0) > 0.0]
        ratio[a] = max(1.0, sum(life[(s, c, a)] for c in cells) / sum(pilot[(s, c)]["arms"][a] for c in cells)) if cells else 1.0
    cost = {}                                              # core-h per run of a cell
    for cell in CELLS[s]:
        row = pilot.get((s, cell)) or pilot[(s, "S8")]
        old, new = arms_of(cell)
        seconds = row["outside"] + sum(row["arms"][a] * ratio[a] for a in old)
        seconds += sum(life.get((s, "S8", a), 0.0) for a in new) if cell in DECLARED else 0.0
        seconds += sum(life.get((s, "H65", a), 0.0) for a in new) if cell == "H65" else 0.0
        cost[cell] = seconds * occupancy.get(s, 1.0) / 3600.0
    jobs = []                                              # (first run, runs, [cells], core-h)
    groups = {}
    for cell in CELLS[s]:
        groups.setdefault((FIRST.get(cell, 2001), runs_of(cell)), []).append(cell)
    for (first, runs), cells in sorted(groups.items()):
        pieces = max(math.ceil(cost[c] * runs / FILL) for c in cells)
        while runs % pieces:                               # equal run ranges
            pieces += 1
        length = runs // pieces
        for piece in range(pieces):
            open_jobs = []
            for cell in sorted(cells, key=lambda c: -cost[c]):
                work = cost[cell] * length
                for job in open_jobs:
                    if job[3] + work <= FILL:
                        job[2].append(cell)
                        job[3] += work
                        break
                else:
                    open_jobs.append([first + piece * length, length, [cell], work])
            jobs.extend(open_jobs)
    if s != "s2":
        jobs.append([2001, 20, ["BN", "BA"], 20 * sum(life.get((s, c, a), 0.0) for c in ("BN", "BA") for a in ("1", "61")) * occupancy.get(s, 1.0) / 3600.0])
    for index, (first, runs, cells, work) in enumerate(jobs, start=1):
        assert work + SETUP <= LIMIT, (s, cells, work)
        cells = [c for c in CELLS[s] + ["BN", "BA"] if c in cells]
        total += work + SETUP
        rows.append(["c-%s-%02d" % (s, index), NAMES[s], "k316_%s.R" % s, ",".join(cells), str(first), str(first + runs - 1), str(runs),
                     "%.2f" % work, "%.2f" % (work + SETUP), "240", ARMS, PATTERN[s]])
    seeds = sum(len(j[2]) * j[1] for j in jobs)
    print("%s: %d jobs, %d cell-seeds, %.1f core-h with set-up" % (NAMES[s], len(jobs), seeds, sum(j[3] + SETUP for j in jobs)))
header = ["job", "script", "run_copy", "cells", "first_run", "last_run", "runs", "projected_work_core_h", "projected_core_h", "timeout_minutes",
          "K124_ARMS", "out_pattern"]
open(out_path, "w").write("\n".join("\t".join(r) for r in [header] + rows) + "\n")
print("all: %d jobs, %.1f core-h with set-up (fill %.0f of %.0f core-h per job)" % (len(rows), total, FILL, LIMIT))
