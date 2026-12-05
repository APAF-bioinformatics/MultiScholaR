# KIT-317 8.1 (d): builds the pinned L0 maps, one per job (a, b, c), from the committed 0.9.1 baseline store. manifest.tsv, l0-cells.tsv, each unit's
# records-summary.tsv and the metrics.tsv rows are PARSED from the 0.9.1 store only; only run, option, induced, variant, design, unit and set (names) are
# used, and no hash, count or measure is used or printed. The fingerprints and counts are compared inside the L0 job by blind-compare.
# One baseline pair per L0 cell that the 0.9.1 run also ran, in the map of the job that runs the cell.
# Usage (package root): python3 <this file> --baseline-root docs/qa/kit-317/baseline-091 --out-dir <folder>
# Writes <folder>/l0-map-<job>.tsv and <folder>/l0-maps.sha256 (job, sha256, pairs). ref_key = <run id>/<script>/<unit>#<run name> (k317BaselineRecord).
import argparse, csv, hashlib, os, sys
here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--baseline-root", required=True); ap.add_argument("--out-dir", required=True); a = ap.parse_args()
root = a.baseline_root
mf = os.path.join(root, "manifest.tsv")
if not os.path.isfile(mf): sys.exit("REFUSED: no manifest.tsv in the baseline root")
man = list(csv.DictReader(open(mf, newline=""), delimiter="\t"))
dest = {m["dest_path"]: m for m in man}
cells = [r for r in csv.DictReader(open(os.path.join(here, "l0-cells.tsv"), newline=""), delimiter="\t") if r["resolved"] == "TRUE"]
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def find_unit_dir(unit, want):
    """The baseline folder of the unit that shares the most carried options (design A, N1, not induced) with the L0 row (limpa and DIA share a unit id;
    SEQC had no supplied cell in 0.9.1, so it overlaps on the rest). The first folder wins a tie."""
    best, best_n = None, 0
    for m in man:
        d = m["dest_path"]
        if d.endswith(f"/{unit}/records-summary.tsv"):
            ud = "/".join(d.split("/")[-4:-1])
            have = {r["option"] for r in csv.DictReader(open(os.path.join(root, ud, "records-summary.tsv"), newline=""), delimiter="\t")
                    if not r["induced"] and r["variant"] == "N1" and r["design"] == "A"}
            if len(want & have) > best_n: best, best_n = ud, len(want & have)
    return best
def find_set(run_id, unit):
    for m in man:
        if m["run_id"] == run_id and m["dest_path"].endswith("/metrics.tsv"):
            f = os.path.join(root, os.path.relpath(m["dest_path"], "docs/qa/kit-317/baseline-091"))
            for r in csv.DictReader(open(f, newline=""), delimiter="\t"):
                if r["unit"] == unit: return r["set"]
    return None
rows = {}
for c in cells:
    ud = find_unit_dir(c["units"], set(c["opts"].split(",")))
    if ud is None: sys.exit(f"REFUSED: unit {c['units']} is not in the baseline store")
    run_id = ud.split("/")[0]
    st = find_set(run_id, c["units"])
    if st is None: sys.exit(f"REFUSED: no scored set name for unit {c['units']}")
    rs = os.path.join(root, ud, "records-summary.tsv")
    for r in csv.DictReader(open(rs, newline=""), delimiter="\t"):
        if r["induced"]: continue
        if r["option"] not in (c["opts"] + "," + c["n2"] + "," + c["designb"]).split(","): continue      # r0.5 H-03: one pair per option this L0 cell runs (the quartet_batch refusal unit runs first_pass_nulls and none only)
        key = "|".join([st, c["units"], c["route"], r["option"], r["variant"], r["design"]])
        # supplied cells compare the matched count; first_pass_nulls on a transcriptomics route is a changed option (KIT-313: RUVs in place of RUVg), so its call counts are expected to
        # differ from 0.9.1 and are not compared (amended r0.5 T-04, Round 4 ruling 3; U-04); the other omics keep the counts, so L0 tests the non-transcriptomics identity prediction blind
        # r0.5 H-01 (KIT-318, VAL-654, 4.2a): the transcriptomics legacy_automatic and legacy_manual pairs drop call_counts too (the legacy grid's RUVs factors move W and the calls by design)
        fields = ("controls_matched" if r["option"] == "supplied_controls" else
                  "fingerprint;matrix_pre_ruv" if (r["option"] in ("first_pass_nulls", "legacy_automatic", "legacy_manual") and c["route"] == "trx_screen") else "fingerprint;matrix_pre_ruv;call_counts")
        rows.setdefault(c["job"], []).append(dict(pair_id=f"{c['l0_id']}:{r['run']}", kind="baseline", l0_key=key, ref_key=f"{ud}#{r['run']}", fields=fields))
# S3 (PROVISIONAL until KIT-314 lands): within-job pairs of the design BD cells, which have no 0.9.1 baseline (1.3): every BD batch option shares the fingerprint and the
# pre-RUV matrix of the BD `none`; the BD `none` matrix equals design A's (its fingerprint differs by design). A refusal-only unit (qpair, lipid_s3) runs only its two batch
# options (declaration 1.3, U-08: no `none` (BD)): it has no within pair.
for c in cells:
    st = find_set(find_unit_dir(c["units"], set(c["opts"].split(","))).split("/")[0], c["units"])
    for tok, variant in (("bd", "N1"), ("bdn2", "N2")):
        opts = [o for o in c.get(tok, "").split(",") if o]
        if not opts: continue
        key = lambda o, v, d: "|".join([st, c["units"], c["route"], o, v, d])
        if "refusal" not in c["l0_id"]:
            for o in opts:
                if o != "none":
                    rows.setdefault(c["job"], []).append(dict(pair_id=f"{c['l0_id']}:bd:{variant}:{o}", kind="within", l0_key=key(o, variant, "BD"), ref_key=key("none", variant, "BD"), fields="fingerprint;matrix_pre_ruv"))
        if "none" in opts: rows.setdefault(c["job"], []).append(dict(pair_id=f"{c['l0_id']}:bd:{variant}:none-vs-A", kind="within", l0_key=key("none", variant, "BD"), ref_key=key("none", variant, "A"), fields="matrix_pre_ruv"))
os.makedirs(a.out_dir, exist_ok=True)
pins = []
for job in sorted({c["job"] for c in cells}):
    path = os.path.join(a.out_dir, f"l0-map-{job}.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pair_id", "kind", "l0_key", "ref_key", "fields"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows.get(job, []))
    pins.append((job, sha(path), len(rows.get(job, []))))
with open(os.path.join(a.out_dir, "l0-maps.sha256"), "w", newline="") as fh:
    for p in pins: fh.write("\t".join(map(str, p)) + "\n")
print("manifest_sha256=" + sha(mf) + " " + " ".join(f"{j}:pairs={n}:sha256={h}" for j, h, n in pins))
