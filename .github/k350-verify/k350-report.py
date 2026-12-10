# KIT-350 verification: the per-case PASS/FAIL table of one run, from the verify jobs' tables.
# Usage: python3 -I k350-report.py <cases.tsv> <artifacts dir> <requested jobs JSON> <job results JSON> <out dir>
# Status: PASS; FAIL (the product: a check of the design import failed); INVALID (the instrument: the reference file is
# not the testers', the data import or the builder save did not complete, a case process ended without a result);
# NOT RUN (no public source pinned for the data, or the job did not run).
import csv
import json
import os
import sys

cases_path, art_dir, requested_json, results_json, out_dir = sys.argv[1:6]
requested = json.loads(requested_json)
results = json.loads(results_json)
os.makedirs(out_dir, exist_ok=True)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


cases = read_tsv(cases_path)
got = {}
for root, _, files in os.walk(art_dir):
    for f in files:
        if f.startswith("k350v-") and f.endswith(".tsv"):
            for row in read_tsv(os.path.join(root, f)):
                got[row["case"]] = row

cols = ["case", "job", "unit", "route", "variant", "status", "tester_design_file", "tester_data_file", "design_import",
        "builder", "resume", "workflow_type", "organism", "formula", "reasons", "seconds"]
rows = []
for c in cases:
    if c["job"] == "none":
        r = {k: "" for k in cols}
        r.update(case=c["case"], job="none", unit=c["unit"], route=c["route"], variant=c["variant"], status="NOT RUN",
                 reasons="no public source is pinned for this data (it exists only in the testers' zip, which is not "
                         "uploaded); needs the owner's decision on a source")
    elif c["job"] not in requested:
        continue
    elif c["case"] in got:
        r = {k: got[c["case"]].get(k, "") for k in cols}
    else:
        r = {k: "" for k in cols}
        r.update(case=c["case"], job=c["job"], unit=c["unit"], route=c["route"], variant=c["variant"],
                 status="NOT RUN", reasons="the job produced no row for this case (job result: %s)"
                 % results.get(c["job"], "unknown"))
    rows.append(r)

with open(os.path.join(out_dir, "k350v-table.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", quoting=csv.QUOTE_NONE, escapechar="\\")
    w.writeheader()
    for r in rows:
        w.writerow(r)

counts = {}
for r in rows:
    counts[r["status"]] = counts.get(r["status"], 0) + 1


def cell(x):
    return (x or "").replace("|", "/").replace("\n", " ")


md = ["### KIT-350 Import Existing Design: per-case results", "",
      "Totals: " + ", ".join("%s %d" % (k, counts[k]) for k in sorted(counts)), "",
      "| case | unit | variant | status | testers' design file | Import Existing Design | builder | resume | reasons |",
      "|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    md.append("| %s |" % " | ".join(cell(r[k]) for k in ["case", "unit", "variant", "status", "tester_design_file",
                                                              "design_import", "builder", "resume", "reasons"]))
with open(os.path.join(out_dir, "k350v-table.md"), "w") as fh:
    fh.write("\n".join(md) + "\n")
print("\n".join(md[:3]))
