#!/usr/bin/env python3
"""KIT-295 run 3 L0: the run's three pinned maps. They are the 0.9.2 maps (kit-317/harness/l0-map-<job>.tsv) with one change: the baseline pairs of the two units that run
limma-voom in run 3 (qbal and schurch-full, D5/VAL-967; the 0.9.1 baseline ran edgeR QL) do not compare call_counts. The fingerprint and the pre-RUV matrix are compared as before
(the test is a DA step, downstream of both). Usage (package root): python3 make-run3-maps.py --out-dir docs/qa/workflow-execution/kit/kit-295/run3-l0"""
import argparse, csv, hashlib, os
H = "docs/qa/workflow-execution/kit/kit-317/harness"
ap = argparse.ArgumentParser(); ap.add_argument("--out-dir", required=True); a = ap.parse_args()
pins = []
for job in ("a", "b", "c"):
    rows = list(csv.DictReader(open(f"{H}/l0-map-{job}.tsv", newline=""), delimiter="\t"))
    for r in rows:
        unit = r["l0_key"].split("|")[1]
        if r["kind"] == "baseline" and unit in ("qbal", "schurch-full"):
            r["fields"] = ";".join(f for f in r["fields"].split(";") if f != "call_counts")
    path = os.path.join(a.out_dir, f"l0-map-{job}.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pair_id", "kind", "l0_key", "ref_key", "fields"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    pins.append((job, hashlib.sha256(open(path, "rb").read()).hexdigest(), len(rows)))
with open(os.path.join(a.out_dir, "l0-maps.sha256"), "w", newline="") as fh:
    for p in pins: fh.write("\t".join(map(str, p)) + "\n")
print(" ".join(f"{j}:pairs={n}:sha256={h[:8]}" for j, h, n in pins))
