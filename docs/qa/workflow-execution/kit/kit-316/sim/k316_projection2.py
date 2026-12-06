#!/usr/bin/env python3
"""KIT-316: the projection of the counted simulator runs, redone on the lifecycle of record (seconds only; no R, no package).
usage: python3 -I k316_projection2.py <pilot dir> <out tsv>
Reads <pilot dir>/pilot-seconds.tsv (the timing-only pilot: seconds per run and per arm, 20 runs per cell, on the pilot head),
<pilot dir>/lifecycle-seconds.tsv (the four lifecycles of record on the landed head: script, cell, arm, mean seconds over
five runs) and the occupancy of the four cores in <pilot dir>/projection.tsv (the pilot's measured ratio per script).
The first projection (k316_projection.py, 301.1 core-h) extrapolated the arms its head could not run. Here they are
measured, and the arms the pilot measured are rescaled, because the code under them changed after the pilot (D6 beside the
after requests, the reference arms' medians, the package routes of lipid/metab, KIT-313's and KIT-314's landed scripts).

Per cell (cells, runs and arms as frozen in predictions.md S5.1), seconds per run =
  the pilot's seconds outside the arms (its total minus its arms: the data, E and the shared work), unchanged,
  + for each of arms 1, 2, 7, 8, 61, 62, 63 the cell runs: the pilot's seconds of the arm in that cell x the arm's ratio,
    ratio = the lifecycle's seconds of the arm summed over the cells both ran / the pilot's over the same cells,
  + arms 17, 51, 52 and 65 on each declared-batch cell at the lifecycle's seconds on S8; arms 31 and 64 on H65 at the
    lifecycle's seconds on H65,
times the occupancy, plus 0.75 core-h of set-up per job of 16 core-h (four-hour jobs). BN and BA: 20 runs of arm 1 and
arm 61 at the lifecycle's seconds. A cell the pilot did not run in a script (lipid/metab's BP25, BP50, BU, BC, BM) takes
the pilot's S8 row of that script.
Two totals are printed. "as measured": the ratios as they are. "floored": no ratio below 1. A lifecycle is five runs per
cell on one runner and the pilot twenty on several, so a ratio below 1 may be a faster runner; the gate reads the higher
total."""
import csv, math, os, re, sys

pilot_dir, out_path = sys.argv[1:3]
NAMES = {"s1": "classic", "s2": "limpa", "s3": "transcriptomics", "s4": "lipid/metab"}
FULL = ["C3", "CR", "S13", "C0", "S14", "T025", "T05", "T1", "C1", "S1", "S4", "S7", "C5", "S3", "S11", "R6N12", "C4", "C7", "G4",
        "G6", "H65", "S8", "BP25", "BP50", "BU", "BC", "BM"]
DECLARED = ["S8", "BP25", "BP50", "BU", "BC", "BM"]
LATE = ["C1", "C7", "G4", "G6"]          # KIT-313's single-cell strata (their own seed blocks, S5.1): shown apart
CELLS = {"s1": FULL, "s3": FULL, "s4": FULL, "s2": ["C0", "C3", "CR", "C5", "T05", "R6N12", "S8", "BU", "H65"]}
PILOT_ARMS = ["1", "2", "7", "8", "61", "62", "63"]
SETUP, JOB = 0.75, 16.0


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
life = {}
for r in table(os.path.join(pilot_dir, "lifecycle-seconds.tsv")):
    life[(r["script"], r["cell"], r["arm"])] = number(r["seconds"])
occupancy = {}
for r in table(os.path.join(pilot_dir, "projection.tsv")):
    hit = re.search(r"\(x([0-9.]+)\)", r.get("idle_cores") or "")
    if hit and r["script"] in by_name:
        occupancy[by_name[r["script"]]] = float(hit.group(1))

lines = ["\t".join(["script", "ratios", "cell_seeds", "pilot_arms_and_outside", "arms_17_51_52_65", "arms_31_64", "rule_cells", "idle_cores", "jobs",
                    "job_setup", "total", "of_it_C1_C7_G4_G6"])]
totals = {"as measured": 0.0, "floored": 0.0}
per_run = {}          # (script, cell) -> core-h per run, floored ratios, set-up in proportion: for the cut order below
for s in ("s1", "s3", "s4", "s2"):
    if not any(key[0] == s for key in life):
        print("no lifecycle of record for", NAMES[s])
        continue
    ratio = {}
    for a in PILOT_ARMS:
        cells = [c for c in CELLS[s] if (s, c, a) in life and pilot.get((s, c), {}).get("arms", {}).get(a, 0.0) > 0.0]
        ratio[a] = sum(life[(s, c, a)] for c in cells) / sum(pilot[(s, c)]["arms"][a] for c in cells) if cells else 1.0
    print("%s: ratio lifecycle / pilot per arm: %s" % (NAMES[s], ", ".join("%s %.2f" % (a, ratio[a]) for a in PILOT_ARMS)))
    for label in ("as measured", "floored"):
        measured = added_batch = added_h65 = late_cells = 0.0
        seeds = 0
        for cell in CELLS[s]:
            row = pilot.get((s, cell)) or pilot[(s, "S8")]
            old, new = arms_of(cell)
            seconds = row["outside"] + sum(row["arms"][a] * (ratio[a] if label == "as measured" else max(ratio[a], 1.0)) for a in old)
            batch = sum(life.get((s, "S8", a), 0.0) for a in new) if cell in DECLARED else 0.0
            h65 = sum(life.get((s, "H65", a), 0.0) for a in new) if cell == "H65" else 0.0
            runs = runs_of(cell)
            seeds += runs
            measured += runs * seconds
            added_batch += runs * batch
            added_h65 += runs * h65
            if cell in LATE:
                late_cells += runs * (seconds + batch + h65)
            if label == "floored":
                per_run[(s, cell)] = (seconds + batch + h65) * occupancy.get(s, 1.0) * (1.0 + SETUP / JOB) / 3600.0
        rule = 0.0
        if s != "s2":
            rule = 20 * sum(life.get((s, c, a), 0.0) for c in ("BN", "BA") for a in ("1", "61"))
            seeds += 40
        work = (measured + added_batch + added_h65 + rule) / 3600.0
        idle = work * (occupancy.get(s, 1.0) - 1.0)
        jobs = max(1, math.ceil((work + idle) / JOB))
        total = work + idle + jobs * SETUP
        totals[label] += total
        share = late_cells / 3600.0 * occupancy.get(s, 1.0) * (1.0 + SETUP / JOB)
        lines.append("\t".join([NAMES[s], label, str(seeds), "%.1f" % (measured / 3600), "%.1f" % (added_batch / 3600), "%.1f" % (added_h65 / 3600),
                                "%.1f" % (rule / 3600), "%.1f (x%.2f)" % (idle, occupancy.get(s, 1.0)), str(jobs), "%.1f" % (jobs * SETUP), "%.1f" % total,
                                "%.1f" % share]))
for label in ("as measured", "floored"):
    lines.append("\t".join(["all", label] + [""] * 8 + ["%.1f" % totals[label], ""]))
open(out_path, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# The cut order of ticket 6.2 at these rates (floored ratios; set-up in proportion; BN and BA left out). For the record:
# the coordinator decided on the first projection that no step is cut.
current = {key: runs_of(key[1]) for key in per_run}
steps = [
    ("1 limpa drops C5, T05, BU", lambda s, c: 0 if s == "s2" and c in ("C5", "T05", "BU") else None),
    ("2 BM and S7 dropped in the three full scripts", lambda s, c: 0 if s != "s2" and c in ("BM", "S7") else None),
    ("3 the median, order and description cells from 300 to 200 runs",
     lambda s, c: 200 if c in ("S14", "T025", "T05", "T1", "C1", "S1", "S4", "S11", "C4", "C7", "G4", "G6", "BP25", "BP50", "BC") else None),
    ("4 the 80 % mark cells from 300 to 200 runs", lambda s, c: 200 if c in ("S8", "R6N12", "S3", "C5", "BU", "H65") else None),
]
value = lambda: sum(current[key] * per_run[key] for key in per_run)
before = value()
cut_lines = ["step\tsaves\tleaves", "no cut\t\t%.1f" % before]
for name, rule in steps:
    for key in current:
        to = rule(*key)
        if to is not None and current[key] > to:
            current[key] = to
    cut_lines.append("%s\t%.1f\t%.1f" % (name, before - value(), value()))
    before = value()
open(os.path.splitext(out_path)[0] + "-cuts.tsv", "w").write("\n".join(cut_lines) + "\n")
print("\n".join(cut_lines))
