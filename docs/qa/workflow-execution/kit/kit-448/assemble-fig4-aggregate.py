#!/usr/bin/env python3
"""Assemble the KIT-448 Figure 4 aggregate folder from the standing runs.

Usage: assemble-fig4-aggregate.py RESULTS_DIR OUT_DIR
RESULTS_DIR holds run-tests-<run id>/ folders (downloaded runner artifacts).
Each output row gets source_run and source_key. The 12 f3_* columns do not exist
in the two runs made before the F3 diagnostic columns (limpa, tmt_tech): NA there.
Only aggregate files are read; nothing per feature.
"""
import csv, os, sys

# (source_key, run id, script folder), in output order
SOURCES = [
    ("cox", "50030026760", "2"),
    ("ion1", "50030032384", "2"),
    ("p15_dia", "50030047115", "2"),
    ("p15_limpa", "50007511074", "2"),
    ("tmt_r0", "50030037398", "2"),
    ("seqc", "50030042174", "2"),
    ("tmt_tech", "50007506937", "2"),
]
FILES = ["ref-measures", "ref-calls", "ref-calls-pooled", "ref-checks",
         "ref-pr-cox", "ref-pr-cox-curve", "ref-feature-hash"]


def read(path):
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return rows[0], rows[1:]


def main(results, out):
    os.makedirs(out, exist_ok=True)
    for name in FILES:
        parts = []
        for key, run, script in SOURCES:
            p = os.path.join(results, "run-tests-" + run, "scripts", script, "out", name + ".tsv")
            if os.path.exists(p):
                parts.append((key, run) + read(p))
        # header: the longest one among the runs (post-fix runs carry the f3_* columns)
        header = max((x[2] for x in parts), key=len)
        with open(os.path.join(out, name + ".tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(header + ["source_run", "source_key"])
            for key, run, h, rows in parts:
                idx = {c: i for i, c in enumerate(h)}
                for r in rows:
                    w.writerow([r[idx[c]] if c in idx else "NA" for c in header] + [run, key])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
