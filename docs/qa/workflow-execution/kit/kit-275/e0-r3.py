# KIT-275 R3 (E0 of the regeneration): lists, against r2.1's audited scripts, every hunk of the changed scripts, each tagged with the R3 clause it implements. Standard library and
# git only: `python3 -I e0-r3.py` from the kit-275 folder. Writes e0-r3.txt; exits 1 on any untagged hunk, any change to a counted script, or a COPY that is not byte-identical.
# R3 changes NO line of r2.1's counted scripts: sim-k275.R (d972252d...), score-k275.R (ee99cbb4...), fixture-k275.R and r2.1's e0/self-test files are unchanged against the commit that
# the counted run bound (0c236901); the regeneration is the new files under regen/, whose every top-level definition is tagged below. The functions marked COPY in regen-core.R are
# checked byte-identical to the lines of score-k275.R; the two per-feature copies of sim lines are printed as diffs.
import difflib, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PIN = "0c236901e2b94d2e9ae30a19015d8fdc54890542"
REL = "docs/qa/workflow-execution/kit/kit-275/"
UNCHANGED = ["sim-k275.R", "score-k275.R", "fixture-k275.R", "crosscheck-k275.R", "e0-diff.py", "e0-r2.py", "selftest/make-selftest.py", "selftest/check-selftest.py", "selftest/run-selftest.R", "pilot/seeds-disjoint.py"]
def show(path): return subprocess.run(["git", "show", "%s:%s%s" % (PIN, REL, path)], check=True, capture_output=True, text=True, cwd=HERE).stdout.split("\n")
TAGS = {   # top-level definition -> the R3 clause it implements
    "regen-core.R": {"M_RHO": "R3.4 (COPY: r2.1's margin)", "M_MATCH": "R3.4 (COPY)", "TOL": "R3.4 (COPY)", "DESIGNS": "R3.4 (COPY)", "PER": "R3.4 (COPY)", "CIDX": "R3.4 (COPY)", "TIER_T": "R3.4 (COPY)",
        "BOOT_B": "R3.4 (COPY)", "le": "R3.4 (COPY)", "gt": "R3.4 (COPY)", "ge": "R3.4 (COPY)", "lt": "R3.4 (COPY)", "num": "R3.4 (COPY)", "covered": "R3.4 (COPY)", "labelB": "R3.4 (COPY)", "labelBp": "R3.4 (COPY)",
        "labelPi": "R3.4 (COPY)", "bootIndex": "R3.4 (COPY: r2.1's index streams)", "idx_cache": "R3.4 (COPY)", "indexOf": "R3.4 (COPY)", "quant": "R3.4 (COPY)", "ratioStat": "R3.4 (COPY)",
        "ratioStatR3": "R3.4 (undefined jackknife limit printed as undefined)", "featIndex": "R3.2 (pair)", "setSig": "R3.2 (pair; the journeys' signature)", "journeyTotals": "R3.3 (tie-in, Q3-2)",
        "PAIR_FIELDS": "R3.2 (pair row)", "formPair": "R3.2 (pair, S, sums)", "GATE_SKIP": "R3.3 (Q3-1)", "ROW_KEY": "R3.3", "gateCompare": "R3.3 (the identity gate)", "gatePasses": "R3.3", "duplicateKeys": "R3.3 (audit item 1: duplicate keys refused)",
        "PAIR_NUMERIC": "R3.2", "pairVec": "R3.4", "cellRow": "R3.4", "regenCells": "R3.4 (B, B', pi, reported rho; no cell unless the gate passed)"},
    "regen-k275.R": {"regen_file": "R3.2", "regen_dir": "R3.2", "kit_dir": "R3.2", "sim_file": "R3.2 (sources the counted sim unchanged)", "SIM_SHA16": "R3.2", "sim_sha": "R3.2", "R21_DIR": "R3.3",
        "REGEN_PLAN": "R3.1 (exactly these journeys)", "REGEN_PAIRS": "R3.1", "EXPECTED_KEYS": "R3.3 (the two LX rows named)", "PAIR_COLUMNS": "R3.2", "unmoderatedVector": "R3.2 (per-feature copy of unmoderatedReading)",
        "journeyTable": "R3.2", "journeyVariances": "R3.2", "lxTable": "R3.2 (copy of lxRow's fit, O6)", "committed_cache": "R3.3", "committedRows": "R3.3", "rowKeys": "R3.3", "pairFrame": "R3.2",
        "regenPairUnit": "R3.1, R3.2, R3.3 (the unit)", "regenChildMain": "R3.2", "regenUnitPlan": "R3.5 (the rehearsal's units)", "regenParentMain": "R3.2, R3.5", "regenRehearsalChecks": "R3.5 (ii), E9, (iii)"},
    "score-regen.R": {"args": "R3.3", "score_file": "R3.3", "regen_dir_scripts": "R3.3", "kit_dir": "R3.3", "readText": "R3.3", "writeTsv": "R3.3", "sha256": "R3.3 (Q3-3)", "readGz": "R3.3",
        "PAIR_ROWS": "R3.3", "TIER_OF_PAIR": "R3.3", "EXPECTED_KEYS": "R3.3", "DATA_SETS": "R3.4", "rowKeys": "R3.3", "pairs_dir": "R3.5 (blind mode)", "out_dir": "R3.5", "job": "R3.5", "files": "R3.5",
        "pairs": "R3.4", "need": "R3.5", "by": "R3.5", "out": "R3.5", "r21_dir": "R3.3", "regen_dir": "R3.3", "dup_new": "R3.3 (audit item 1)", "dup_old": "R3.3 (audit item 1)", "dup_pair": "R3.3 (audit item 1)", "gate": "R3.3", "addGate": "R3.3", "oneLine0": "R3.3", "finish": "R3.3 (no cell unless the gate passed)",
        "lib_ref": "R3.3 (Q3-3)", "libs": "R3.3 (Q3-3)", "r21_rows_files": "R3.3", "new_rows_files": "R3.3", "pair_files": "R3.2", "old_all": "R3.3", "new_all": "R3.3", "warn_rows": "R3.3 (Q3-1)",
        "chk_files": "R3.3", "chk": "R3.3", "failing": "R3.3", "hyb": "R3.3 (cell-level gate)", "keep": "R3.3", "rel": "R3.3", "substituted": "R3.3", "new_key": "R3.3", "hyb_out": "R3.3", "run": "R3.3",
        "r21_cells": "R3.3", "r21_decision": "R3.3", "same": "R3.3", "gate_ok": "R3.3", "cells": "R3.4", "counts": "R3.5"},
    "selftest/make-regen-selftest.py": {}, "selftest/check-regen-selftest.py": {}, "selftest/run-regen-selftest.R": {}, "seeds-disjoint.py": {}}
out, bad = [], 0
for path in UNCHANGED:
    same = subprocess.run(["git", "diff", "--quiet", PIN, "--", REL + path], cwd=HERE).returncode == 0
    out.append("%s: %s against %s (r2.1's counted version)" % (path, "unchanged (0 hunks)" if same else "CHANGED: NOT ALLOWED", PIN[:8])); bad += 0 if same else 1
for path, tags in TAGS.items():
    full = os.path.join(HERE, "regen", path)
    text = open(full).read().split("\n")
    out.append("=" * 100); out.append("regen/%s: new file, %d lines" % (path, len(text)))
    if not tags: out.append("  tests and runner scripts: tagged R3.5 / R3.3 as a whole (self-test of the clauses above)"); continue
    for i, line in enumerate(text):
        m = re.match(r"^([A-Za-z_.][A-Za-z0-9_.]*) <- ", line)
        if m:
            name = m.group(1); tag = tags.get(name)
            out.append("  line %d  %-22s [%s]" % (i + 1, name, tag if tag else "UNTAGGED")); bad += 0 if tag else 1
# the COPY check: byte-identical to score-k275.R's lines
score = open(os.path.join(HERE, "score-k275.R")).read().split("\n")
core = open(os.path.join(HERE, "regen", "regen-core.R")).read().split("\n")
def block(lines, name):
    i = next(k for k, l in enumerate(lines) if l.startswith(name + " <- "))
    j = i + 1
    while j < len(lines) and (lines[j].startswith((" ", "\t"))): j += 1
    if lines[i].rstrip().endswith("{") and j < len(lines) and lines[j].startswith("}"): j += 1
    return lines[i:j]
for name, t in TAGS["regen-core.R"].items():
    if "COPY" not in t: continue
    a, b = block(core, name), block(score, name)
    same = a == b
    out.append("COPY %-12s %s" % (name, "byte-identical to score-k275.R" if same else "DIFFERS: NOT ALLOWED")); bad += 0 if same else 1
# the per-feature copies of sim lines (printed)
sim = open(os.path.join(HERE, "sim-k275.R")).read().split("\n")
regen = open(os.path.join(HERE, "regen", "regen-k275.R")).read().split("\n")
for a_name, b_name in (("unmoderatedReading", "unmoderatedVector"), ("lxRow", "lxTable")):
    d = list(difflib.unified_diff(block(sim, a_name), block(regen, b_name), "sim-k275.R " + a_name, "regen-k275.R " + b_name, n=1, lineterm=""))
    out.append("per-feature copy (R3.2): %s -> %s, %d diff lines (printed):" % (a_name, b_name, len(d))); out += ["    " + l for l in d]
out.append("e0-r3: %d untagged, changed or non-identical item(s)" % bad)
open(os.path.join(HERE, "e0-r3.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(l for l in out if l.startswith(("e0-r3", "COPY", "per-feature")) or "UNTAGGED" in l or "NOT ALLOWED" in l or l.endswith("(0 hunks)")))
sys.exit(1 if bad else 0)
